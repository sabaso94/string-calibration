"""Eligible pairs of one reference, their labels and their scores.

The eligible pairs are every pair of proteins that both appear in the
reference (minus pairs a strict reference sets aside). They are fixed once,
here, before any score is looked at, so every score column of a ``Pairs``
object is graded on the same pairs. A score of 0 marks the below-150 group:
pairs STRING does not list, or whose score falls below 150.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from mpn.references import Reference
from mpn.scores import SCORE_FLOOR


@dataclass
class Pairs:
    proteins: np.ndarray  # code -> STRING ID, sorted
    i: np.ndarray  # int32, i < j
    j: np.ndarray  # int32
    true: np.ndarray  # bool
    score: dict[str, np.ndarray]  # column -> int16, 0 = below 150
    depth: np.ndarray  # int16, sets per protein, indexed by code

    def __len__(self) -> int:
        return len(self.i)


def _pair_index(a: np.ndarray, b: np.ndarray, n: int) -> np.ndarray:
    """Position of pair (a, b), a < b, in ``np.triu_indices(n, 1)`` order."""
    a = a.astype(np.int64)
    b = b.astype(np.int64)
    return a * n - a * (a + 1) // 2 + (b - a - 1)


def build_pairs(ref: Reference, scores: pd.DataFrame, score_cols: list[str], floor: bool = True) -> Pairs:
    """Eligible pairs of ``ref`` with ``score_cols`` looked up from ``scores``.

    With ``floor`` (the default) scores below 150 become 0, the below-150
    group. ``floor=False`` keeps channel scores as listed, for recombination.
    """
    proteins = np.array(sorted(set().union(*ref.sets.values())) if ref.sets else [], dtype=object)
    n = len(proteins)
    code = pd.Index(proteins)
    i, j = np.triu_indices(n, 1)
    total = len(i)

    true = np.zeros(total, dtype=bool)
    depth = np.zeros(n, dtype=np.int16)
    for members in ref.sets.values():
        c = np.sort(code.get_indexer(list(members)))
        depth[c] += 1
        a, b = np.triu_indices(len(c), 1)
        true[_pair_index(c[a], c[b], n)] = True

    score = {}
    a = code.get_indexer(scores["protein1"]) if len(scores) else np.array([], dtype=np.int64)
    b = code.get_indexer(scores["protein2"]) if len(scores) else np.array([], dtype=np.int64)
    found = (a >= 0) & (b >= 0) & (a != b)
    lo, hi = np.minimum(a[found], b[found]), np.maximum(a[found], b[found])
    idx = _pair_index(lo, hi, n)
    for col in score_cols:
        s = np.zeros(total, dtype=np.int16)
        v = scores[col].to_numpy()[found].astype(np.int16) if len(scores) else np.array([], dtype=np.int16)
        s[idx] = np.where(v >= SCORE_FLOOR, v, 0) if floor else v
        score[col] = s

    keep = None
    if ref.excluded_pairs:
        ex = [tuple(sorted(code.get_indexer(list(p)))) for p in ref.excluded_pairs]
        ex = np.array([e for e in ex if e[0] >= 0], dtype=np.int64).reshape(-1, 2)
        keep = np.ones(total, dtype=bool)
        keep[_pair_index(ex[:, 0], ex[:, 1], n)] = False

    def sel(x):
        return x if keep is None else x[keep]

    return Pairs(
        proteins=proteins,
        i=sel(i).astype(np.int32),
        j=sel(j).astype(np.int32),
        true=sel(true),
        score={k: sel(v) for k, v in score.items()},
        depth=depth,
    )
