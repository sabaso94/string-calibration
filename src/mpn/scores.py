"""Load STRING 12.5 ``links.full`` files and recompute the combined score.

The combination rule follows STRING's own ``combine_subscores.v2.py``
(https://stringdb-downloads.org/download/combine_subscores.v2.py), vectorised:

1. each channel score is divided by 1000, raised to the prior if below it, and
   has the prior removed: s' = (s - p) / (1 - p);
2. direct and transferred evidence of a channel are combined first,
   1 - (1 - a)(1 - b);
3. channels are combined as 1 - prod(1 - s');
4. the prior is added back exactly once, (1 - prod)(1 - p) + p, and the result
   is truncated to an integer on the 0-1000 scale.

The homology column is not used for v12 files. Releases before v12 scale the
co-occurrence and text-mining channels by 1 - homology (``homology=True``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

PRIOR = 0.041
SCORE_FLOOR = 150

# Channel groups as in STRING's script. Members of a tuple (direct, transferred)
# are combined before the product over channels. STRING spells "cooccurence".
FUNCTIONAL_GROUPS: tuple[tuple[str, ...], ...] = (
    ("neighborhood", "neighborhood_transferred"),
    ("fusion",),
    ("cooccurence",),
    ("coexpression", "coexpression_transferred"),
    ("experiments", "experiments_transferred"),
    ("database", "database_transferred"),
    ("textmining", "textmining_transferred"),
)
PHYSICAL_GROUPS: tuple[tuple[str, ...], ...] = (
    ("experiments", "experiments_transferred"),
    ("database", "database_transferred"),
    ("textmining", "textmining_transferred"),
)
DATABASE = ("database", "database_transferred")
# Channels that releases before v12 scale by 1 - homology.
HOMOLOGY_SCALED = ("cooccurence", "textmining")

# STRING truncates with int(x * 1000); the epsilon keeps exact values such as
# 0.9 from truncating to 899 through floating-point error.
_EPS = 1e-9


def load_links(path: Path) -> pd.DataFrame:
    """Read a ``protein.links.full`` or ``protein.physical.links.full`` file.

    STRING lists every pair in both directions; only rows with
    ``protein1 < protein2`` are kept. Score columns are int16.
    """
    header = pd.read_csv(path, sep=" ", nrows=0).columns
    dtypes = {c: (str if c in ("protein1", "protein2") else np.int16) for c in header}
    df = pd.read_csv(path, sep=" ", dtype=dtypes)
    return df[df.protein1 < df.protein2].reset_index(drop=True)


def _prior_away(scores: np.ndarray) -> np.ndarray:
    s = np.maximum(scores / 1000.0, PRIOR)
    return (s - PRIOR) / (1.0 - PRIOR)


def recombine(df: pd.DataFrame, groups, drop: tuple[str, ...] = (), homology: bool = False) -> np.ndarray:
    """Combined score (int16, 0-1000 scale) from the channel columns of ``df``.

    Columns named in ``drop`` count as 0. With ``homology`` (STRING releases
    before v12), the co-occurrence and text-mining channels are scaled by
    1 - homology after their prior is removed.
    """
    one_minus = np.ones(len(df))
    for group in groups:
        part = np.ones(len(df))
        for col in group:
            if col in drop:
                continue
            part *= 1.0 - _prior_away(df[col].to_numpy(dtype=np.float64))
        if homology and group[0] in HOMOLOGY_SCALED:
            part = 1.0 - (1.0 - part) * (1.0 - df["homology"].to_numpy(dtype=np.float64) / 1000.0)
        one_minus *= part
    combined = (1.0 - one_minus) * (1.0 - PRIOR) + PRIOR
    return np.floor(combined * 1000 + _EPS).astype(np.int16)


def with_scores(df: pd.DataFrame, groups) -> pd.DataFrame:
    """Add the ``recomputed`` score and the score without database evidence."""
    out = df.copy()
    out["recomputed"] = recombine(df, groups)
    out["no_database"] = recombine(df, groups, drop=DATABASE)
    return out
