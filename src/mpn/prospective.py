"""The prospective check: an older STRING score graded on screens it could not have seen.

Design and predictions are fixed in ``docs/prospective-design.md``. STRING
v11.5 scores are graded on two affinity-purification screens that STRING
imported only in v12.0, and on Reactome for comparison. Unlike a curated
reference, a screen says which pairs it tested: every bait against every
protein the screen can detect. A tested pair is true when the screen reports
it and unsupported otherwise.

The model and the bootstrap are those of the main audit. Its third model term
(the annotation-depth bin for curated references) holds the abundance bin of
the pair's less abundant protein for the screens.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from mpn.analysis import _Listed, _or_rows, group_tables, prepare, study_table
from mpn.calibration import reliability
from mpn.ids import ensg_to_string, entrez_to_string, uniprot_to_string
from mpn.references import load_reactome
from mpn.scores import DATABASE, FUNCTIONAL_GROUPS, SCORE_FLOOR, load_links, recombine
from mpn.study import GROUPS, group_codes, group_cutoffs, pair_group

# Alias sources of STRING v11.5 (they were renamed in v12).
V11_GENEID_SOURCES = (
    "Ensembl_HGNC_Entrez_Gene_ID", "Ensembl_HGNC_Entrez_Gene_ID(supplied_by_NCBI)", "Ensembl_UniProt_DR_GeneID",
    "Ensembl_HGNC_UniProt_ID(supplied_by_UniProt)_DR_GeneID", "BLAST_UniProt_DR_GeneID", "BLAST_KEGG_GENEID",
)
V11_UNIPROT_SOURCES = ("Ensembl_UniProt_AC", "BLAST_UniProt_AC")

# The three graded scores: which channel groups each one combines.
SCORES = {
    "all": tuple(g for g in FUNCTIONAL_GROUPS if g != DATABASE),
    "literature": tuple(g for g in FUNCTIONAL_GROUPS if g[0] in ("experiments", "textmining")),
    "literature_free": tuple(g for g in FUNCTIONAL_GROUPS
                             if g[0] in ("neighborhood", "fusion", "cooccurence", "coexpression")),
}
ABUNDANCE_BINS = ("not detected", "lower half", "upper half")
NO_GAP_MAX_RATIO = 4.0
OR_COLUMNS = ["reference", "score", "level", "estimate", "lo", "hi", "matched", "matched_on", "skipped", "reps",
              "verdict"]


@dataclass(frozen=True)
class Screen:
    """Tested pairs of one screen, in STRING IDs: every bait against every protein of ``universe``."""

    name: str
    baits: frozenset[str]
    universe: frozenset[str]  # every detectable protein, baits included
    true: frozenset[tuple[str, str]]  # reported pairs, each sorted
    removed: frozenset[tuple[str, str]] = frozenset()  # tested pairs set aside, each sorted
    info: dict = field(default_factory=dict)


def _pair(a: str, b: str) -> tuple[str, str]:
    return (a, b) if a < b else (b, a)


def load_opencell(path: Path, table: dict) -> Screen:
    """OpenCell interactions: targets are the baits; the universe is every protein in the file."""
    df = pd.read_csv(path, dtype=str, usecols=["target_ensg_id", "interactor_ensg_id"])
    t, i = df.target_ensg_id.map(table), df.interactor_ensg_id.map(table)
    ok = t.notna() & i.notna() & (t != i)
    baits = frozenset(t.dropna())
    return Screen(
        name="opencell", baits=baits, universe=baits | frozenset(i.dropna()),
        true=frozenset(_pair(a, b) for a, b in zip(t[ok], i[ok])),
        info={"baits_in_file": df.target_ensg_id.nunique(), "baits_mapped": len(baits),
              "reported_pairs_in_file": len(df)},
    )


def _gene_ids(path: Path, cols: list[str]) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, usecols=cols)


def load_bioplex_new_baits(directed: Path, baits_new_list: Path, baits_old_list: Path, network: Path,
                           old_pairs: Path, table: dict) -> Screen:
    """BioPlex 3.0 restricted to baits that the previous release did not have.

    True pairs are edges with a new bait as the bait. Proteins that were
    already baits before are never counted as new, and pairs that the previous
    release reported are set aside.
    """
    new_genes = set(_gene_ids(baits_new_list, ["GeneID"]).GeneID)
    old_genes = set(_gene_ids(baits_old_list, ["GeneID"]).GeneID)
    old_baits = {table[g] for g in old_genes if g in table}
    baits = frozenset(table[g] for g in new_genes - old_genes if g in table) - old_baits
    net = _gene_ids(network, ["GeneA", "GeneB"])
    universe = frozenset(pd.concat([net.GeneA, net.GeneB]).map(table).dropna()) | baits
    edges = _gene_ids(directed, ["Bait GeneID", "Prey GeneID"])
    b, p = edges["Bait GeneID"].map(table), edges["Prey GeneID"].map(table)
    ok = b.notna() & p.notna() & (b != p) & b.isin(baits)
    old = _gene_ids(old_pairs, ["GeneA", "GeneB"])
    oa, ob = old.GeneA.map(table), old.GeneB.map(table)
    old_ok = oa.notna() & ob.notna() & (oa != ob)
    removed = frozenset(_pair(x, y) for x, y in zip(oa[old_ok], ob[old_ok]))
    return Screen(
        name="bioplex3_new_baits", baits=baits, universe=universe,
        true=frozenset(_pair(x, y) for x, y in zip(b[ok], p[ok])) - removed, removed=removed,
        info={"baits_new_in_file": len(new_genes - old_genes), "baits_mapped": len(baits),
              "baits_previous_release": len(old_genes)},
    )


def score_table(links_path: Path) -> pd.DataFrame:
    """Unordered pairs of a v11.5 ``links.full`` file with the three graded scores (int16)."""
    df = load_links(links_path)
    out = df[["protein1", "protein2"]].copy()
    for name, groups in SCORES.items():
        out[name] = recombine(df, groups, homology=True)
    return out


def recomputed_agreement(links_path: Path) -> dict:
    """How closely the v11.5 rule reproduces the published combined score."""
    df = load_links(links_path)
    d = np.abs(recombine(df, FUNCTIONAL_GROUPS, homology=True).astype(int) - df["combined_score"].to_numpy().astype(int))
    return {"pairs": len(df), "share_within_1": float((d <= 1).mean()), "max_difference": int(d.max())}


def dated_study_table(aliases: pd.DataFrame, g2p: pd.DataFrame, taxid: int, max_genes: int, pmid_max: int) -> pd.DataFrame:
    """Study groups from the papers with a PubMed ID up to ``pmid_max``."""
    return study_table(aliases, g2p[g2p["PubMed_ID"] <= pmid_max], taxid, max_genes, V11_GENEID_SOURCES)


def abundance_codes(paxdb_path: Path, proteins: np.ndarray) -> np.ndarray:
    """Per protein: 0 not detected, 1 lower half, 2 upper half of the detected proteins."""
    px = pd.read_csv(paxdb_path, sep="\t", comment="#", header=None, usecols=[0, 1], names=["protein", "abundance"])
    px = px[px.abundance > 0].groupby("protein")["abundance"].max()
    median = float(px.median())
    ab = px.reindex(proteins).to_numpy()
    return np.where(np.isnan(ab), 0, np.where(ab <= median, 1, 2)).astype(np.int8)


@dataclass
class ScreenPairs:
    """Tested pairs of a screen that STRING lists, with labels, scores and covariates."""

    screen: Screen
    proteins: np.ndarray
    i: np.ndarray
    j: np.ndarray
    true: np.ndarray
    score: dict[str, np.ndarray]  # 0 = below 150
    group: np.ndarray
    abundance: np.ndarray
    counts: dict


def screen_pairs(screen: Screen, scores: pd.DataFrame, cols: list[str], study: pd.DataFrame,
                 abundance: np.ndarray | None = None, proteins: np.ndarray | None = None) -> ScreenPairs:
    """Look up the tested pairs of ``screen`` in ``scores``.

    ``abundance`` holds one code per protein of ``proteins`` (default: the
    sorted universe). Pairs absent from ``scores`` are only counted.
    """
    if proteins is None:
        proteins = np.array(sorted(screen.universe), dtype=object)
    n = len(proteins)
    code = pd.Index(proteins)
    is_bait = np.isin(proteins, list(screen.baits))

    def keys(pairs) -> np.ndarray:
        if not pairs:
            return np.array([], dtype=np.int64)
        ab = np.array([code.get_indexer(list(p)) for p in pairs], dtype=np.int64)
        ab = ab[(ab >= 0).all(axis=1)]
        return np.minimum(ab[:, 0], ab[:, 1]) * n + np.maximum(ab[:, 0], ab[:, 1])

    true_keys, removed_keys = keys(screen.true), keys(screen.removed)
    a = code.get_indexer(scores["protein1"]).astype(np.int64)
    b = code.get_indexer(scores["protein2"]).astype(np.int64)
    found = (a >= 0) & (b >= 0) & (a != b)
    found[found] &= is_bait[a[found]] | is_bait[b[found]]
    lo, hi = np.minimum(a[found], b[found]), np.maximum(a[found], b[found])
    key = lo * n + hi
    keep = ~np.isin(key, removed_keys)
    lo, hi, key = lo[keep], hi[keep], key[keep]
    score = {}
    for col in cols:
        v = scores[col].to_numpy()[found][keep].astype(np.int16)
        score[col] = np.where(v >= SCORE_FLOOR, v, 0).astype(np.int16)
    true = np.isin(key, true_keys)
    s = study.set_index("protein")
    groups = pd.Series(pd.Categorical(s["group_focused"], categories=GROUPS, ordered=True), index=s.index)
    gcodes = group_codes(proteins, groups)
    ab = np.zeros(n, dtype=np.int8) if abundance is None else abundance
    n_baits = int(is_bait.sum())
    removed_tested = int(np.count_nonzero(is_bait[removed_keys // n] | is_bait[removed_keys % n])) if len(removed_keys) else 0
    counts = {
        "baits": n_baits, "detectable_proteins": n,
        "tested_pairs": n_baits * (n - 1) - n_baits * (n_baits - 1) // 2 - removed_tested,
        "reported_pairs": len(true_keys), "pairs_set_aside": removed_tested,
        "proteins_without_group": int(np.count_nonzero(gcodes < 0)),
        **{f"listed_pairs_{c}": int(np.count_nonzero(score[c])) for c in cols},
        **{f"reported_listed_pairs_{c}": int(np.count_nonzero(true & (score[c] > 0))) for c in cols},
        **screen.info,
    }
    return ScreenPairs(screen, proteins, lo.astype(np.int32), hi.astype(np.int32), true, score,
                       pair_group(gcodes, lo, hi), np.minimum(ab[lo], ab[hi]).astype(np.int8), counts)


def verdict(lo: float, hi: float) -> str:
    """The reading fixed in advance: gap, no gap, or inconclusive."""
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "not estimable"
    if lo > 1:
        return "gap above 1"
    if hi < 1:
        return "gap below 1"
    return "no gap" if hi / lo < NO_GAP_MAX_RATIO else "inconclusive"


def _label(rows: pd.DataFrame, reference: str, score: str, matched_on: str) -> pd.DataFrame:
    if rows.empty:
        return pd.DataFrame(columns=OR_COLUMNS)
    out = rows.rename(columns={"depth_matched": "matched"}).assign(reference=reference, score=score)
    out["matched_on"] = np.where(out["matched"], matched_on, "nothing")
    out["verdict"] = [verdict(lo, hi) for lo, hi in zip(out.lo, out.hi)]
    return out[OR_COLUMNS]


def screen_tables(sp: ScreenPairs, col: str, reps: int, seed: int) -> dict[str, pd.DataFrame]:
    m = sp.score[col] > 0
    listed = _Listed(sp.i[m], sp.j[m], sp.score[col][m], sp.true[m], sp.group[m], sp.abundance[m])
    c = listed.cells(None)
    rel = pd.concat([reliability(c, by=["group"]), reliability(c, by=[]).assign(group="all")], ignore_index=True)
    rows, status = _or_rows(len(sp.proteins), listed.cells, "group", "well", reps, seed)
    return {"or": _label(pd.DataFrame(rows), sp.screen.name, col, "abundance"),
            "reliability": rel.assign(reference=sp.screen.name, score=col), "status": status}


def run(raw: Path, files: dict, taxid: int, max_genes: int, pmid_max: int, set_size: dict,
        reps: int, seed: int) -> dict[str, pd.DataFrame]:
    """Every table of the prospective check from the raw files named in ``files``."""
    raw = Path(raw)
    aliases = pd.read_csv(raw / files["aliases"], sep="\t", dtype=str)
    scores = score_table(raw / files["links"])
    g2p = pd.read_csv(raw / files["gene2pubmed"], sep="\t")
    study = dated_study_table(aliases, g2p, taxid, max_genes, pmid_max)
    cols = list(SCORES)

    ors, rels, counts = [], [], []
    agreement = recomputed_agreement(raw / files["links"])
    cut = group_cutoffs(study["focused"])
    counts += [{"reference": "all", "key": k, "value": v} for k, v in {**agreement, **cut, "pmid_max": pmid_max}.items()]

    reactome = load_reactome(raw / files["reactome"], uniprot_to_string(aliases, V11_UNIPROT_SOURCES),
                             lo=set_size["lo"], hi=set_size["hi"])
    prep = prepare(reactome, scores, study, cols)
    for col in cols:
        t = group_tables(prep, col, reps, seed)
        ors.append(_label(t["or"], "reactome", col, "annotation depth"))
        rels.append(t["reliability"].assign(reference="reactome", score=col))
    counts += [{"reference": "reactome", "key": k, "value": v} for k, v in {
        "proteins": prep.n_proteins, "eligible_pairs": len(prep.pairs), "true_pairs": int(prep.pairs.true.sum()),
        **{f"listed_pairs_{c}": int(np.count_nonzero(prep.pairs.score[c])) for c in cols}}.items()]
    del prep

    screens = [
        load_opencell(raw / files["opencell"], ensg_to_string(aliases)),
        load_bioplex_new_baits(raw / files["bioplex_directed"], raw / files["bioplex_baits_new"],
                               raw / files["bioplex_baits_old"], raw / files["bioplex_network"],
                               raw / files["bioplex_old_pairs"], entrez_to_string(aliases, V11_GENEID_SOURCES)),
    ]
    for screen in screens:
        proteins = np.array(sorted(screen.universe), dtype=object)
        sp = screen_pairs(screen, scores, cols, study, abundance_codes(raw / files["paxdb"], proteins), proteins)
        status = {}
        for col in cols:
            t = screen_tables(sp, col, reps, seed)
            ors.append(t["or"])
            rels.append(t["reliability"])
            status[f"fit_status_{col}"] = t["status"]
        counts += [{"reference": screen.name, "key": k, "value": v} for k, v in {**sp.counts, **status}.items()]
    return {"or": pd.concat(ors, ignore_index=True), "reliability": pd.concat(rels, ignore_index=True),
            "counts": pd.DataFrame(counts)}
