"""Reference sets (pathways, terms or complexes) keyed by STRING protein IDs.

Every loader maps identifiers to STRING IDs *before* applying size rules, so
aliases that collapse onto one STRING protein can never create self-pairs or
undersized sets. Pathway and term references keep sets of 3-100 proteins
(spec section 6); complex references keep complexes of at least 2 proteins.
Each loader records what it excluded, and why, in ``Reference.excluded``.
"""

from __future__ import annotations

import gzip
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path
from typing import Literal

import pandas as pd

from mpn.ids import MappingReport, map_ids

Network = Literal["functional", "physical"]
Label = Literal["independent", "held-out", "in-sample"]

COMPLEX_MIN = 2
GO_COMPLEX_ROOT = "GO:0032991"
# Complex Portal evidence codes for complexes inferred from other species or
# from related proteins (checked against the 2026-11-20 file headers, column
# "Evidence Code"): orthology, paralogy, homology, sequence similarity.
CP_HOMOLOGY_CODES = ("ECO:0005544", "ECO:0005546", "ECO:0005610", "ECO:0000250")
GO_EXCLUDED_EVIDENCE = ("IEA", "ND")


@dataclass(frozen=True)
class Reference:
    name: str
    organism: int
    network: Network
    label: Label
    sets: dict[str, frozenset[str]]
    excluded: dict[str, int]
    mapping: MappingReport
    excluded_pairs: frozenset[frozenset[str]] = field(default_factory=frozenset)


def filter_sizes(sets: dict[str, frozenset[str]], lo: int = 3, hi: int | None = 100) -> tuple[dict, int]:
    """Keep sets with ``lo <= size <= hi``; return the kept sets and how many were dropped."""
    kept = {k: v for k, v in sets.items() if len(v) >= lo and (hi is None or len(v) <= hi)}
    return kept, len(sets) - len(kept)


def _strip_isoform(acc: str) -> str:
    return acc.split("-", 1)[0]


def _build(
    name: str,
    organism: int,
    network: Network,
    label: Label,
    raw_sets: dict[str, list[str]],
    table: dict,
    lo: int,
    hi: int | None,
    excluded: Counter | None = None,
) -> Reference:
    excluded = Counter() if excluded is None else excluded
    all_ids = [i for members in raw_sets.values() for i in members]
    mapping, report = map_ids(all_ids, table)
    sets: dict[str, frozenset[str]] = {}
    for key, members in raw_sets.items():
        raw = set(members)
        mapped = frozenset(mapping[i] for i in raw if i in mapping)
        sets[key] = mapped
        if len(raw) >= lo and len(mapped) < lo:
            excluded["too_small_after_mapping"] += 1
            del sets[key]
    sets, dropped = filter_sizes(sets, lo, hi)
    excluded["size_window"] += dropped
    return Reference(name, organism, network, label, sets, dict(excluded), report)


def load_reactome(path: Path, table: dict, organism: int = 9606, lo: int = 3, hi: int | None = 100) -> Reference:
    """Reactome ``UniProt2Reactome.txt`` (lowest-level pathways), curated TAS rows only."""
    cols = ["uniprot", "pathway", "url", "pathway_name", "evidence", "species"]
    df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype=str)
    df = df[(df.species == "Homo sapiens") & (df.evidence == "TAS") & df.pathway.str.startswith("R-HSA-")]
    raw = defaultdict(list)
    for acc, pw in zip(df.uniprot, df.pathway):
        raw[pw].append(_strip_isoform(acc))
    return _build("reactome", organism, "functional", "held-out", raw, table, lo, hi)


def load_kegg(
    link_tsv: Path,
    organism: int,
    table: dict,
    overview_prefixes: tuple[str, ...] = ("011", "012"),
    excluded_maps: tuple[str, ...] = (),
    lo: int = 3,
    hi: int | None = 100,
) -> Reference:
    """KEGG REST ``link/<org>/pathway`` output: ``path:hsa00010<TAB>hsa:10327``.

    Human genes are NCBI Gene IDs, yeast genes are systematic names; ``table``
    maps either to STRING IDs.
    """
    raw = defaultdict(list)
    dropped_maps = set()
    with open(link_tsv) as fh:
        for line in fh:
            if not line.strip():
                continue
            path_id, gene = line.rstrip("\n").split("\t")
            map_id = path_id.split(":", 1)[1]
            number = re.sub(r"^[a-z]+", "", map_id)
            if number.startswith(tuple(overview_prefixes)) or number in excluded_maps:
                dropped_maps.add(map_id)
                continue
            raw[map_id].append(gene.split(":", 1)[1])
    excluded = Counter({"overview_or_family_map": len(dropped_maps)})
    name = {9606: "kegg_human", 4932: "kegg_yeast"}[organism]
    return _build(name, organism, "functional", "in-sample", raw, table, lo, hi, excluded)


def _read_obo(obo: Path) -> dict[str, dict]:
    """GO terms: id -> {namespace, parents (is_a and part_of), is_a}."""
    terms: dict[str, dict] = {}
    current = None
    with open(obo) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("["):
                current = {"parents": set(), "is_a": set(), "obsolete": False} if line == "[Term]" else None
                continue
            if current is None or ":" not in line:
                continue
            tag, value = line.split(":", 1)
            value = value.split("!", 1)[0].strip()
            if tag == "id":
                terms[value] = current
            elif tag == "namespace":
                current["namespace"] = value
            elif tag == "is_a":
                current["parents"].add(value)
                current["is_a"].add(value)
            elif tag == "relationship" and value.startswith("part_of "):
                current["parents"].add(value.split()[1])
            elif tag == "is_obsolete" and value == "true":
                current["obsolete"] = True
    return terms


def _ancestors(terms: dict[str, dict], key: str = "parents") -> dict[str, frozenset[str]]:
    memo: dict[str, frozenset[str]] = {}

    def up(t: str) -> frozenset[str]:
        if t not in memo:
            memo[t] = frozenset()  # guards against cycles
            acc = {t}
            for p in terms.get(t, {}).get(key, ()):
                acc |= up(p)
            memo[t] = frozenset(acc)
        return memo[t]

    for t in terms:
        up(t)
    return memo


def _read_gaf(gaf: Path, aspect: str) -> pd.DataFrame:
    rows = []
    with gzip.open(gaf, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            c = line.rstrip("\n").split("\t")
            if c[8] != aspect or "NOT" in c[3].split("|"):
                continue
            rows.append((c[1], c[4], c[6]))
    return pd.DataFrame(rows, columns=["gene", "go", "evidence"])


def load_go_bp(gaf: Path, obo: Path, table: dict, organism: int = 4932, lo: int = 3, hi: int | None = 100) -> Reference:
    """GO biological process: no IEA or ND, no NOT, propagated over is_a and part_of."""
    terms = _read_obo(obo)
    anc = _ancestors(terms)
    ann = _read_gaf(gaf, "P")
    ann = ann[~ann.evidence.isin(GO_EXCLUDED_EVIDENCE)]
    raw = defaultdict(set)
    for gene, go in zip(ann.gene, ann.go):
        for t in anc.get(go, (go,)):
            if terms.get(t, {}).get("namespace") == "biological_process":
                raw[t].add(gene)
    raw = {k: sorted(v) for k, v in raw.items()}
    return _build("gobp_yeast", organism, "functional", "independent", raw, table, lo, hi)


def load_go_complexes(gaf: Path, obo: Path, table: dict, organism: int = 9606) -> Reference:
    """Direct annotations to descendants of 'protein-containing complex'.

    Used only to build the CORUM-strict exclusion, so it keeps every evidence
    code (being broad removes more potentially copied pairs). STRING imports
    GO complexes, hence the held-out label.
    """
    terms = _read_obo(obo)
    anc = _ancestors(terms, key="is_a")
    complexes = {t for t, a in anc.items() if GO_COMPLEX_ROOT in a and t != GO_COMPLEX_ROOT}
    ann = _read_gaf(gaf, "C")
    ann = ann[ann.go.isin(complexes)]
    raw = defaultdict(list)
    for gene, go in zip(ann.gene, ann.go):
        raw[go].append(_strip_isoform(gene))
    return _build("go_complexes_human", organism, "physical", "held-out", raw, table, COMPLEX_MIN, None)


def _cp_members(field_value: str) -> list[str]:
    out = []
    for token in str(field_value).split("|"):
        acc = token.split("(", 1)[0].strip()
        if not acc or acc == "-" or ":" in acc or acc.startswith(("URS", "CPX-")):
            continue  # small molecules, RNAs, nested complexes (already expanded)
        out.append(_strip_isoform(acc))
    return out


def load_complex_portal(tsv: Path, organism: int, table: dict) -> Reference:
    """Complex Portal curated complextab file, homology-inferred complexes excluded."""
    df = pd.read_csv(tsv, sep="\t", dtype=str)
    inferred = df["Evidence Code"].fillna("").str.contains("|".join(CP_HOMOLOGY_CODES), regex=True)
    excluded = Counter({"inferred_by_homology": int(inferred.sum())})
    raw = {ac: _cp_members(m) for ac, m in zip(df.loc[~inferred, "#Complex ac"], df.loc[~inferred, "Expanded participant list"])}
    label: Label = "in-sample" if organism == 4932 else "held-out"
    name = {9606: "cp_human", 4932: "cp_yeast"}[organism]
    return _build(name, organism, "physical", label, raw, table, COMPLEX_MIN, None, excluded)


def load_corum(path: Path, table: dict, strict_exclude: set[frozenset[str]] | None = None) -> Reference:
    """CORUM 5.0 human complexes.

    The human file has no orthology-inferred complexes (every complex lists a
    purification method and human subunits only), so that exclusion counts 0.
    In strict mode, every eligible pair (both proteins in CORUM) that shares a
    Complex Portal or GO complex is recorded in ``excluded_pairs`` and removed
    from grading downstream, whether or not CORUM itself links the pair.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    raw = {
        cid: [_strip_isoform(a) for a in str(members).split(";") if a and a != "None"]
        for cid, members in zip(df.complex_id, df.subunits_uniprot_id)
    }
    excluded = Counter({"inferred_by_homology": 0})
    ref = _build("corum_full", 9606, "physical", "independent", raw, table, COMPLEX_MIN, None, excluded)
    if strict_exclude is None:
        return ref
    members = set().union(*ref.sets.values()) if ref.sets else set()
    pairs = {p for p in strict_exclude if len(p) == 2 and p <= members}
    return Reference("corum_strict", ref.organism, ref.network, ref.label, ref.sets, ref.excluded, ref.mapping,
                     frozenset(pairs))


def complex_pairs(ref: Reference) -> set[frozenset[str]]:
    """Every pair of proteins that share at least one set of ``ref``."""
    out: set[frozenset[str]] = set()
    for members in ref.sets.values():
        out.update(frozenset(p) for p in combinations(sorted(members), 2))
    return out
