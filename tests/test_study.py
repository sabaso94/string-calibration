import numpy as np
import pandas as pd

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


def _g2p(rows):
    return pd.DataFrame(rows, columns=["#tax_id", "GeneID", "PubMed_ID"])


def test_focused_excludes_big_papers():
    rows = [(9606, g, 1) for g in range(1, 102)]  # paper 1 covers 101 genes
    rows += [(9606, 1, 2), (9606, 2, 2)]  # paper 2 covers 2 genes
    rows += [(9606, 1, 2)]  # duplicate row
    rows += [(10090, 1, 3)]  # other organism
    g2p = _g2p(rows)
    focused = focused_counts(g2p, 9606, max_genes=100)
    assert focused.get(1) == 1 and focused.get(2) == 1 and 3 not in focused.index
    assert raw_counts(g2p, 9606).get(1) == 2


def test_focused_keeps_paper_at_cap():
    g2p = _g2p([(9606, g, 1) for g in range(1, 101)])  # exactly 100 genes
    assert focused_counts(g2p, 9606, max_genes=100).get(1) == 1


def test_max_over_geneids():
    counts = pd.Series({10: 3, 11: 8, 12: 1})
    out = protein_counts({"P1": [10, 11], "P2": [12], "P3": [99], "P4": []}, counts)
    assert out.to_dict() == {"P1": 8, "P2": 1, "P3": 0}


def test_groups_25_50_25():
    counts = pd.Series(np.arange(1, 101), index=[f"P{k}" for k in range(100)])
    groups = assign_groups(counts)
    assert list(groups.cat.categories) == list(GROUPS)
    assert groups.value_counts().to_dict() == {"little": 25, "typical": 50, "well": 25}
    assert group_cutoffs(counts) == {"little_max": 25, "well_min": 76}


def test_pair_takes_less_studied():
    codes = np.array([0, 1, 2], dtype=np.int8)  # little, typical, well
    i = np.array([0, 1, 1]); j = np.array([2, 2, 0])
    assert pair_group(codes, i, j).tolist() == [0, 1, 0]


def test_no_geneid_gives_minus_one():
    groups = assign_groups(pd.Series({"P1": 1, "P2": 50, "P3": 100, "P4": 70}))
    codes = group_codes(np.array(["P1", "P2", "PX"]), groups)
    assert codes.tolist() == [0, 1, -1]
    assert pair_group(codes, np.array([0, 1]), np.array([2, 2])).tolist() == [-1, -1]


def test_depth_bins():
    di = np.array([1, 2, 3, 4, 9, 5], dtype=np.int16)
    dj = np.array([5, 5, 5, 5, 4, 1], dtype=np.int16)
    assert depth_bin(di, dj).tolist() == [0, 1, 1, 2, 2, 0]
