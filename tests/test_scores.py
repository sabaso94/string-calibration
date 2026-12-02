import gzip

import numpy as np
import pandas as pd
import pytest

from mpn.scores import FUNCTIONAL_GROUPS, PHYSICAL_GROUPS, load_links, recombine, with_scores

CASES = [
    (taxid, kind, groups)
    for taxid in (9606, 4932)
    for kind, groups in (("links.full", FUNCTIONAL_GROUPS), ("physical.links.full", PHYSICAL_GROUPS))
]


def _path(data_dir, taxid, kind):
    return data_dir / f"{taxid}.protein.{kind}.v12.5.txt.gz"


@pytest.mark.parametrize("taxid,kind,groups", CASES)
def test_load_links_unordered(data_dir, taxid, kind, groups):
    df = load_links(_path(data_dir, taxid, kind))
    with gzip.open(_path(data_dir, taxid, kind), "rt") as fh:
        raw_rows = sum(1 for _ in fh) - 1
    assert (df.protein1 < df.protein2).all()
    assert len(df) * 2 == raw_rows
    assert (df.drop(columns=["protein1", "protein2"]).dtypes == np.int16).all()


@pytest.mark.parametrize("taxid,kind,groups", CASES)
def test_recombine_matches_published(data_dir, taxid, kind, groups):
    df = load_links(_path(data_dir, taxid, kind))
    diff = np.abs(recombine(df, groups).astype(int) - df.combined_score.astype(int))
    assert (diff <= 1).mean() >= 0.99
    assert diff.max() <= 3


def _row(**channels) -> pd.DataFrame:
    cols = sorted({c for g in FUNCTIONAL_GROUPS for c in g})
    row = {"protein1": ["9606.A"], "protein2": ["9606.B"], **{c: [0] for c in cols}, "combined_score": [0]}
    for k, v in channels.items():
        row[k] = [v]
    return pd.DataFrame(row)


def test_drop_database():
    out = with_scores(_row(database=900), FUNCTIONAL_GROUPS)
    assert out.recomputed.iloc[0] == 900
    assert out.no_database.iloc[0] == 41


def test_zero_channels_give_prior():
    assert recombine(_row(), FUNCTIONAL_GROUPS)[0] == 41


def test_drop_columns_count_as_zero():
    df = _row(textmining=500, experiments=700)
    assert recombine(df, FUNCTIONAL_GROUPS, drop=("textmining",))[0] == recombine(
        _row(experiments=700), FUNCTIONAL_GROUPS
    )[0]


def test_recombine_homology_scales_cooccurrence_and_textmining():
    cols = [c for g in FUNCTIONAL_GROUPS for c in g]
    df = pd.DataFrame({c: [0, 0] for c in cols} | {"homology": [500, 500]})
    df.loc[0, "textmining"] = 800
    df.loc[1, "experiments"] = 800
    plain = recombine(df, FUNCTIONAL_GROUPS)
    scaled = recombine(df, FUNCTIONAL_GROUPS, homology=True)
    assert plain.tolist() == [800, 800]
    # text mining: (0.8 - 0.041) / 0.959 * 0.5 * 0.959 + 0.041 = 0.4205; experiments unchanged
    assert scaled.tolist() == [420, 800]
