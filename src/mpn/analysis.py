"""Build the inputs of one declared analysis and compute its tables.

Every analysis in ``config/analyses.yaml`` produces the same five tables:

- ``reliability``: reliability-curve bins per level of the contrast
- ``below150``: the observed rate in the below-150 group
- ``auroc``: ranking quality per level (supplementary)
- ``or``: same-score odds ratios, plain and depth-matched, with bootstrap intervals
- ``counts``: mapping, exclusion and pair counts, and the fit status

The kinds of analysis differ only in what the contrast is: the study group
(``group``), the channel (``channel``), the study group within each channel
(``group_by_channel``), the organism (``organism``) or both proteins' study
groups (``grid``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from mpn.calibration import (
    GRID_LABELS,
    GROUP_LABELS,
    MIN_BIN_PAIRS,
    FitFailed,
    auroc,
    below150,
    bootstrap,
    cells,
    fit_same_score,
    grid_codes,
    pair_weights,
    reliability,
)
from mpn.ids import GENEID_SOURCES, entrez_to_string, geneids, sgd_to_string, uniprot_to_string
from mpn.pairs import Pairs, build_pairs
from mpn.references import (
    Reference,
    complex_pairs,
    load_complex_portal,
    load_corum,
    load_go_bp,
    load_go_complexes,
    load_kegg,
    load_reactome,
)
from mpn.scores import FUNCTIONAL_GROUPS, PHYSICAL_GROUPS, load_links, recombine, with_scores
from mpn.study import (
    GROUPS,
    assign_groups,
    depth_bin,
    focused_counts,
    group_codes,
    group_cutoffs,
    pair_group,
    protein_counts,
    raw_counts,
)

NETWORK_GROUPS = {"functional": FUNCTIONAL_GROUPS, "physical": PHYSICAL_GROUPS}
LINK_FILES = {"functional": "links.full", "physical": "physical.links.full"}
OR_COLUMNS = ["level", "estimate", "lo", "hi", "depth_matched", "skipped", "reps"]


# --------------------------------------------------------------------- inputs


def aliases_path(raw: Path, organism: int) -> Path:
    return Path(raw) / f"{organism}.protein.aliases.v12.5.txt.gz"


def read_aliases(raw: Path, organism: int) -> pd.DataFrame:
    return pd.read_csv(aliases_path(raw, organism), sep="\t", dtype=str)


def score_table(links_path: Path, network: str) -> pd.DataFrame:
    """Unordered pairs with the recomputed score, the score without database
    evidence and every channel's own score (``ch_<channel>``), all int16."""
    groups = NETWORK_GROUPS[network]
    df = with_scores(load_links(links_path), groups)
    out = df[["protein1", "protein2", "recomputed", "no_database"]].copy()
    for g in groups:
        out[f"ch_{g[0]}"] = recombine(df, [g])
    return out


def study_table(aliases: pd.DataFrame, g2p: pd.DataFrame, g2p_taxid: int, max_genes: int = 100,
                geneid_sources=GENEID_SOURCES) -> pd.DataFrame:
    """Per protein with a Gene ID: focused and raw counts and both study groups."""
    gids = geneids(aliases, geneid_sources)
    focused = protein_counts(gids, focused_counts(g2p, g2p_taxid, max_genes))
    raw = protein_counts(gids, raw_counts(g2p, g2p_taxid))
    out = pd.DataFrame({"focused": focused, "raw": raw.reindex(focused.index)})
    out["group_focused"] = assign_groups(out["focused"]).astype(str)
    out["group_raw"] = assign_groups(out["raw"]).astype(str)
    out.index.name = "protein"
    return out.reset_index()


def build_reference(name: str, spec: dict, raw: Path, cfg: dict) -> Reference:
    """Build one reference of ``analyses.yaml: references`` from the raw files."""
    raw = Path(raw)
    org = spec["organism"]
    lo = cfg["set_size"]["lo"]
    hi = spec.get("hi", cfg["set_size"]["hi"])
    loader = spec["loader"]
    al = read_aliases(raw, org)
    if loader == "reactome":
        ref = load_reactome(raw / "UniProt2Reactome.txt", uniprot_to_string(al), lo=lo, hi=hi)
    elif loader == "kegg":
        org_code = {9606: "hsa", 4932: "sce"}[org]
        table = entrez_to_string(al) if org == 9606 else sgd_to_string(al)
        ref = load_kegg(raw / f"kegg_{org_code}_pathway.tsv", org, table,
                        overview_prefixes=tuple(cfg["kegg_overview_prefixes"]),
                        excluded_maps=tuple(cfg["kegg_excluded_maps"]), lo=lo, hi=hi)
    elif loader == "go_bp":
        ref = load_go_bp(raw / "sgd.gaf.gz", raw / "go-basic.obo", sgd_to_string(al), lo=lo, hi=hi)
    elif loader == "complex_portal":
        tax = {9606: "9606", 4932: "559292"}[org]
        ref = load_complex_portal(raw / f"complexportal_{tax}.tsv", org, uniprot_to_string(al))
    elif loader in ("corum_full", "corum_strict"):
        table = uniprot_to_string(al)
        exclude = None
        if loader == "corum_strict":
            cp = load_complex_portal(raw / "complexportal_9606.tsv", 9606, table)
            goc = load_go_complexes(raw / "goa_human.gaf.gz", raw / "go-basic.obo", table)
            exclude = complex_pairs(cp) | complex_pairs(goc)
        ref = load_corum(raw / "corum_humanComplexes.txt", table, strict_exclude=exclude)
    else:
        raise ValueError(f"unknown loader {loader!r}")
    return Reference(name, ref.organism, ref.network, ref.label, ref.sets, ref.excluded, ref.mapping,
                     ref.excluded_pairs)


# ------------------------------------------------------------------- prepared


@dataclass
class Prepared:
    """One reference's eligible pairs with each pair's study group and depth bin."""

    ref: Reference
    pairs: Pairs
    codes: np.ndarray  # per protein: 0 little, 1 typical, 2 well, -1 no Gene ID
    group: np.ndarray  # per pair: the less-studied protein's code
    grid: np.ndarray  # per pair: both proteins' groups (GRID_LABELS code)
    depth: np.ndarray  # per pair: depth-bin code
    cutoffs: dict = field(default_factory=dict)

    @property
    def n_proteins(self) -> int:
        return len(self.pairs.proteins)


def prepare(ref: Reference, scores: pd.DataFrame, study: pd.DataFrame, score_cols: list[str],
            counts: str = "focused", floor: bool = True) -> Prepared:
    pairs = build_pairs(ref, scores, score_cols, floor=floor)
    s = study.set_index("protein")
    groups = pd.Series(pd.Categorical(s[f"group_{counts}"], categories=GROUPS, ordered=True), index=s.index)
    codes = group_codes(pairs.proteins, groups)
    return Prepared(
        ref=ref,
        pairs=pairs,
        codes=codes,
        group=pair_group(codes, pairs.i, pairs.j),
        grid=grid_codes(codes, pairs.i, pairs.j),
        depth=depth_bin(pairs.depth[pairs.i], pairs.depth[pairs.j]),
        cutoffs=group_cutoffs(s[counts]),
    )


@dataclass
class _Listed:
    """Arrays restricted to listed pairs of one score column (cells only use these)."""

    i: np.ndarray
    j: np.ndarray
    score: np.ndarray
    true: np.ndarray
    group: np.ndarray
    depth: np.ndarray

    @classmethod
    def of(cls, prep: Prepared, col: str, grid: bool = False, offset: int = 0) -> "_Listed":
        s = prep.pairs.score[col]
        m = s > 0
        g = prep.grid if grid else prep.group
        return cls(prep.pairs.i[m] + offset, prep.pairs.j[m] + offset, s[m], prep.pairs.true[m], g[m], prep.depth[m])

    def cells(self, protein_w: np.ndarray | None, labels=GROUP_LABELS) -> pd.DataFrame:
        pw = None if protein_w is None else pair_weights(protein_w, self.i, self.j)
        return cells(self.score, self.true, self.group, self.depth, pw, labels)


# --------------------------------------------------------------------- tables


def _or_rows(n_proteins: int, make_cells, contrast: str, ref_level: str, reps: int, seed: int,
             extra: dict | None = None) -> tuple[list[dict], str]:
    rows: list[dict] = []
    status = "ok"
    for depth_matched in (False, True):
        def stat(w, dm=depth_matched):
            return fit_same_score(make_cells(w), contrast, ref_level, dm)
        try:
            res = bootstrap(n_proteins, stat, reps=reps, seed=seed)
        except FitFailed as err:
            status = f"not estimable: {err}"
            continue
        for level, est in res.estimate.items():
            rows.append({"level": level, "estimate": est, "lo": res.lo[level], "hi": res.hi[level],
                         "depth_matched": depth_matched, "skipped": res.skipped, "reps": res.reps,
                         "ref_level": ref_level, **(extra or {})})
    return rows, status


def _counts(prep: Prepared, col: str | None = None) -> dict:
    r = prep.ref
    out = {
        "reference": r.name, "label": r.label, "organism": r.organism, "network": r.network,
        "sets": len(r.sets), "proteins": prep.n_proteins,
        "ids_mapped": r.mapping.mapped, "ids_ambiguous": r.mapping.ambiguous, "ids_absent": r.mapping.absent,
        "excluded_pairs": len(r.excluded_pairs),
        "eligible_pairs": len(prep.pairs), "true_pairs": int(prep.pairs.true.sum()),
        "proteins_without_group": int(np.count_nonzero(prep.codes < 0)),
        "little_max_papers": prep.cutoffs.get("little_max"), "well_min_papers": prep.cutoffs.get("well_min"),
    }
    out.update({f"excluded_{k}": v for k, v in r.excluded.items()})
    if col is not None:
        out["listed_pairs"] = int(np.count_nonzero(prep.pairs.score[col]))
    return out


def _frame(rows: list[dict], columns: list[str]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=columns) if not rows else pd.DataFrame(rows)


def group_tables(prep: Prepared, col: str, reps: int, seed: int, grid: bool = False) -> dict[str, pd.DataFrame]:
    labels = GRID_LABELS if grid else GROUP_LABELS
    ref_level = "well-well" if grid else "well"
    listed = _Listed.of(prep, col, grid=grid)
    c = listed.cells(None, labels)
    rel = pd.concat([reliability(c, by=["group"]), reliability(c, by=[]).assign(group="all")], ignore_index=True)
    g = prep.grid if grid else prep.group
    b150 = below150(prep.pairs.score[col], prep.pairs.true, g) if not grid else pd.DataFrame(
        columns=["group", "n", "k", "observed"])
    levels = ["all", *[lv for lv in labels[1:] if lv in set(c.group)]]
    au = pd.DataFrame({"group": levels, "auroc": [auroc(c, lv) for lv in levels]})
    rows, status = _or_rows(prep.n_proteins, lambda w: listed.cells(w, labels), "group", ref_level, reps, seed)
    counts = {**_counts(prep, col), "score": col, "fit_status": status}
    return {"reliability": rel, "below150": b150, "auroc": au,
            "or": _frame(rows, OR_COLUMNS), "counts": _kv(counts)}


def _eligible_channels(prep: Prepared, channels: list[str]) -> list[str]:
    return [ch for ch in channels if np.count_nonzero(prep.pairs.score[f"ch_{ch}"]) >= MIN_BIN_PAIRS]


def channel_tables(prep: Prepared, channels: list[str], ref_level: str, reps: int, seed: int) -> dict:
    chans = _eligible_channels(prep, channels)
    listed = {ch: _Listed.of(prep, f"ch_{ch}") for ch in chans}

    def stacked(w):
        return pd.concat([listed[ch].cells(w).assign(channel=ch) for ch in chans], ignore_index=True)

    c = stacked(None)
    rel = reliability(c, by=["channel"])
    b150 = pd.concat([below150(prep.pairs.score[f"ch_{ch}"], prep.pairs.true, prep.group).query("group == 'all'")
                      .assign(channel=ch) for ch in chans], ignore_index=True) if chans else pd.DataFrame()
    au = pd.DataFrame({"channel": chans, "auroc": [auroc(c[c.channel == ch], "all") for ch in chans]})
    if ref_level not in chans:
        rows, status = [], f"not estimable: {ref_level} has fewer than {MIN_BIN_PAIRS} listed pairs"
    elif len(chans) < 2:
        rows, status = [], f"not estimable: only {ref_level} has at least {MIN_BIN_PAIRS} listed pairs"
    else:
        rows, status = _or_rows(prep.n_proteins, stacked, "channel", ref_level, reps, seed)
    counts = {**_counts(prep), "channels": ",".join(chans),
              "channels_left_out": ",".join(ch for ch in channels if ch not in chans), "fit_status": status}
    return {"reliability": rel, "below150": b150, "auroc": au, "or": _frame(rows, OR_COLUMNS), "counts": _kv(counts)}


def group_by_channel_tables(prep: Prepared, channels: list[str], reps: int, seed: int) -> dict:
    parts: dict[str, list[pd.DataFrame]] = {k: [] for k in ("reliability", "below150", "auroc", "or")}
    statuses = []
    for ch in _eligible_channels(prep, channels):
        t = group_tables(prep, f"ch_{ch}", reps, seed)
        for k in parts:
            parts[k].append(t[k].assign(channel=ch))
        statuses.append(f"{ch}: {t['counts'].set_index('key').loc['fit_status', 'value']}")
    out = {k: (pd.concat(v, ignore_index=True) if v else pd.DataFrame(columns=OR_COLUMNS if k == "or" else []))
           for k, v in parts.items()}
    out["counts"] = _kv({**_counts(prep), "fit_status": "; ".join(statuses) or "no channel with enough pairs"})
    return out


def organism_tables(preps: list[Prepared], col: str, ref_level: str, reps: int, seed: int) -> dict:
    offsets = np.cumsum([0, *[p.n_proteins for p in preps]])
    listed = [_Listed.of(p, col, offset=int(o)) for p, o in zip(preps, offsets[:-1])]
    names = [str(p.ref.organism) for p in preps]

    def stacked(w):
        return pd.concat([lst.cells(w).assign(organism=nm) for lst, nm in zip(listed, names)], ignore_index=True)

    c = stacked(None)
    rel = reliability(c, by=["organism"])
    b150 = pd.concat([below150(p.pairs.score[col], p.pairs.true, p.group).query("group == 'all'").assign(organism=nm)
                      for p, nm in zip(preps, names)], ignore_index=True)
    au = pd.DataFrame({"organism": names, "auroc": [auroc(c[c.organism == nm], "all") for nm in names]})
    rows, status = _or_rows(int(offsets[-1]), stacked, "organism", ref_level, reps, seed)
    counts = {"fit_status": status, "score": col}
    for p, nm in zip(preps, names):
        counts.update({f"{nm}_{k}": v for k, v in _counts(p, col).items()})
    return {"reliability": rel, "below150": b150, "auroc": au, "or": _frame(rows, OR_COLUMNS), "counts": _kv(counts)}


def _kv(d: dict) -> pd.DataFrame:
    return pd.DataFrame({"key": list(d), "value": [str(v) for v in d.values()]})


def write_tables(tables: dict[str, pd.DataFrame], outdir: Path, analysis: str) -> None:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for name, df in tables.items():
        df.to_csv(outdir / f"{name}_{analysis}.tsv", sep="\t", index=False)


def run_analysis(spec: dict, refs: list[Reference], scores: list[pd.DataFrame], study: list[pd.DataFrame],
                 channels: dict[str, list[str]], reps: int, seed: int) -> dict[str, pd.DataFrame]:
    """Compute the five tables of one analysis declared in ``analyses.yaml``."""
    kind = spec["kind"]
    counts = spec.get("counts", "focused")
    if kind == "organism":
        col = spec["score"]
        preps = [prepare(r, s, st, [col], counts) for r, s, st in zip(refs, scores, study)]
        return organism_tables(preps, col, str(spec["ref_level"]), reps, seed)
    (ref,), (sc,), (st,) = refs, scores, study
    if kind in ("group", "grid"):
        prep = prepare(ref, sc, st, [spec["score"]], counts)
        return group_tables(prep, spec["score"], reps, seed, grid=(kind == "grid"))
    chans = channels[ref.network]
    prep = prepare(ref, sc, st, [f"ch_{c}" for c in chans], counts)
    if kind == "channel":
        return channel_tables(prep, chans, spec["ref_level"], reps, seed)
    if kind == "group_by_channel":
        return group_by_channel_tables(prep, chans, reps, seed)
    raise ValueError(f"unknown analysis kind {kind!r}")
