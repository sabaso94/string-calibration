"""Focused publication counts, study groups and annotation-depth bins.

Study groups are cut within each organism at the 25th and 75th percentiles of
the focused publication count, over proteins that have a Gene ID: little-studied
(count <= q25), typical, and well-studied (count > q75). A pair takes the group
of its less-studied protein; proteins without a Gene ID get code -1.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

GROUPS = ("little", "typical", "well")
DEPTH_BINS = ("1", "2-3", "4+")
NO_GROUP = -1


def _taxon(g2p: pd.DataFrame, taxid: int) -> pd.DataFrame:
    t = g2p[g2p["#tax_id"] == taxid][["GeneID", "PubMed_ID"]]
    return t.drop_duplicates()


def focused_counts(g2p: pd.DataFrame, taxid: int, max_genes: int = 100) -> pd.Series:
    """GeneID -> papers that mention it and at most ``max_genes`` genes of the organism."""
    t = _taxon(g2p, taxid)
    genes_per_paper = t.groupby("PubMed_ID")["GeneID"].transform("size")
    return t[genes_per_paper <= max_genes].groupby("GeneID").size()


def raw_counts(g2p: pd.DataFrame, taxid: int) -> pd.Series:
    """GeneID -> every paper that mentions it (sensitivity run)."""
    return _taxon(g2p, taxid).groupby("GeneID").size()


def protein_counts(geneids: dict[str, list[int]], counts: pd.Series) -> pd.Series:
    """STRING ID -> the largest count over its Gene IDs.

    Proteins with Gene IDs but no paper get 0; proteins without a Gene ID are
    left out (they stay in the overall curves but in no study group).
    """
    lookup = counts.to_dict()
    out = {p: max(lookup.get(g, 0) for g in ids) for p, ids in geneids.items() if ids}
    return pd.Series(out, dtype=np.int64)


def _quartiles(counts: pd.Series) -> tuple[float, float]:
    q25, q75 = np.percentile(counts.to_numpy(), [25, 75])
    return float(q25), float(q75)


def assign_groups(counts: pd.Series) -> pd.Series:
    q25, q75 = _quartiles(counts)
    labels = np.where(counts <= q25, "little", np.where(counts > q75, "well", "typical"))
    return pd.Series(pd.Categorical(labels, categories=GROUPS, ordered=True), index=counts.index)


def group_cutoffs(counts: pd.Series) -> dict[str, int]:
    """Paper counts at the cut-offs: little-studied <= little_max, well-studied >= well_min."""
    q25, q75 = _quartiles(counts)
    return {"little_max": math.floor(q25), "well_min": math.floor(q75) + 1}


def group_codes(proteins: np.ndarray, groups: pd.Series) -> np.ndarray:
    """Per-protein group code (0 little, 1 typical, 2 well, -1 none), aligned to ``proteins``."""
    codes = pd.Series(groups.cat.codes.to_numpy(), index=groups.index)
    return codes.reindex(proteins).fillna(NO_GROUP).to_numpy().astype(np.int8)


def pair_group(groups_by_code: np.ndarray, i: np.ndarray, j: np.ndarray) -> np.ndarray:
    """The group of the less-studied protein; -1 when either protein has no group."""
    return np.minimum(groups_by_code[i], groups_by_code[j]).astype(np.int8)


def depth_bin(depth_i: np.ndarray, depth_j: np.ndarray) -> np.ndarray:
    """Depth of the less-annotated protein, binned 1 / 2-3 / 4+ and coded 0 / 1 / 2."""
    d = np.minimum(depth_i, depth_j)
    return np.select([d <= 1, d <= 3], [0, 1], default=2).astype(np.int8)
