"""Calibration statistics on per-cell aggregates.

Listed pairs (score >= 150) are aggregated into cells, one per (score, study
group, depth bin), holding the (weighted) number of pairs ``n`` and of true
pairs ``k``. Reliability curves, the same-score odds ratio and AUROC are all
computed from cells, so their cost does not grow with the number of pairs.

The uncertainty comes from a protein-level Poisson bootstrap: each protein
gets a Poisson(1) weight per replicate and a pair's weight is the product of
its two proteins' weights. Replicates in which a model cannot be fitted (for
instance because a study group got zero total weight) are skipped and counted,
never turned into an odds ratio of 0 or infinity.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import ConvergenceWarning, PerfectSeparationWarning

from mpn.study import DEPTH_BINS, GROUPS

EDGES = (150, 200, 300, 400, 500, 600, 700, 800, 900, 1000)
MIN_BIN_PAIRS = 100
CLIP = (0.150, 0.999)
GROUP_LABELS = np.array(["none", *GROUPS], dtype=object)  # index = code + 1
DEPTH_LABELS = np.array(DEPTH_BINS, dtype=object)
# Both proteins' study groups, unordered: code = position in this list - 1.
GRID_LABELS = np.array(
    ["none", "little-little", "little-typical", "little-well", "typical-typical", "typical-well", "well-well"],
    dtype=object,
)
_GRID_CODE = {(0, 0): 0, (0, 1): 1, (0, 2): 2, (1, 1): 3, (1, 2): 4, (2, 2): 5}


class FitFailed(RuntimeError):
    """The calibration model could not be fitted on these cells."""


@dataclass(frozen=True)
class BootstrapResult:
    estimate: dict[str, float]
    lo: dict[str, float]
    hi: dict[str, float]
    skipped: int
    reps: int


def poisson_weights(n_proteins: int, rng: np.random.Generator) -> np.ndarray:
    return rng.poisson(1.0, n_proteins).astype(np.float32)


def pair_weights(protein_w: np.ndarray, i: np.ndarray, j: np.ndarray) -> np.ndarray:
    return protein_w[i] * protein_w[j]


def grid_codes(groups_by_code: np.ndarray, i: np.ndarray, j: np.ndarray) -> np.ndarray:
    """Unordered pair of both proteins' study groups, coded into ``GRID_LABELS`` (-1 = none)."""
    a, b = groups_by_code[i].astype(np.int64), groups_by_code[j].astype(np.int64)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    lut = np.full((3, 3), -1, dtype=np.int8)
    for (x, y), c in _GRID_CODE.items():
        lut[x, y] = c
    out = np.full(len(a), -1, dtype=np.int8)
    ok = lo >= 0
    out[ok] = lut[lo[ok], hi[ok]]
    return out


def cells(
    score: np.ndarray,
    true: np.ndarray,
    group: np.ndarray,
    depth: np.ndarray,
    pair_w: np.ndarray | None = None,
    labels: np.ndarray = GROUP_LABELS,
) -> pd.DataFrame:
    """Aggregate listed pairs into (score, group, depth) cells with totals ``n`` and ``k``.

    ``group`` holds codes into ``labels`` offset by one (code -1 is ``labels[0]``, "none").
    """
    listed = score > 0
    s = score[listed].astype(np.int64)
    g = len(labels)
    key = (s * g + (group[listed].astype(np.int64) + 1)) * 3 + depth[listed].astype(np.int64)
    size = 1001 * g * 3
    w = None if pair_w is None else pair_w[listed].astype(np.float64)
    t = true[listed]
    n = np.bincount(key, weights=w, minlength=size)
    k = np.bincount(key[t], weights=None if w is None else w[t], minlength=size)
    occupied = np.flatnonzero(n > 0) if pair_w is None else np.flatnonzero(np.bincount(key, minlength=size))
    out = pd.DataFrame({
        "score": (occupied // (3 * g)).astype(np.int16),
        "group": labels[(occupied // 3) % g],
        "depth": DEPTH_LABELS[occupied % 3],
        "n": n[occupied],
        "k": k[occupied],
    })
    return out


def _bin_labels(score: pd.Series, edges=EDGES) -> pd.Series:
    labels = [f"{a}-{b - 1}" for a, b in zip(edges[:-1], edges[1:])]
    return pd.cut(score, bins=list(edges), right=False, labels=labels)


def reliability(cells_df: pd.DataFrame, by: list[str], edges=EDGES) -> pd.DataFrame:
    """Reliability-curve table: one row per bin (and per ``by`` level)."""
    c = cells_df.assign(bin=_bin_labels(cells_df["score"], edges), sn=cells_df["score"] * cells_df["n"])
    g = c.groupby([*by, "bin"], observed=True)[["n", "k", "sn"]].sum().reset_index()
    g = g[g["n"] > 0]
    g["mean_score"] = g["sn"] / g["n"] / 1000
    g["observed"] = g["k"] / g["n"]
    g["drawn"] = g["n"] >= MIN_BIN_PAIRS
    g["bin"] = g["bin"].astype(str)
    return g[[*by, "bin", "mean_score", "observed", "n", "drawn"]].reset_index(drop=True)


def below150(score: np.ndarray, true: np.ndarray, group: np.ndarray, pair_w: np.ndarray | None = None) -> pd.DataFrame:
    """Observed rate of true pairs in the below-150 group, per study group and overall."""
    below = score == 0
    w = np.ones(len(score)) if pair_w is None else pair_w.astype(np.float64)
    rows = []
    for label, mask in [("all", below), *[(GROUP_LABELS[c + 1], below & (group == c)) for c in (-1, 0, 1, 2)]]:
        n = float(w[mask].sum())
        k = float(w[mask & true].sum())
        if n > 0:
            rows.append({"group": label, "n": n, "k": k, "observed": k / n})
    return pd.DataFrame(rows, columns=["group", "n", "k", "observed"])


def _logit(p: np.ndarray) -> np.ndarray:
    return np.log(p / (1 - p))


def fit_same_score(
    cells_df: pd.DataFrame, contrast: str, ref_level: str, depth_matched: bool, clip=CLIP
) -> dict[str, float]:
    """Same-score odds ratios: exp(c) per level of ``contrast`` against ``ref_level``.

    Binomial GLM of k/n on logit(score) plus treatment-coded ``contrast``
    (plus depth-bin dummies when ``depth_matched``), weighted by n. Rows with
    the level "none" (proteins without a study group) are left out. Scores
    are clipped to ``clip`` before the logit.
    """
    c = cells_df[(cells_df[contrast] != "none") & (cells_df["n"] > 0)]
    levels = [lv for lv in pd.unique(cells_df.loc[cells_df[contrast] != "none", contrast]) if lv != ref_level]
    totals = c.groupby(contrast)["n"].sum()
    for lv in [ref_level, *levels]:
        if totals.get(lv, 0) <= 0:
            raise FitFailed(f"level {lv!r} has no weight")
    x = [np.ones(len(c)), _logit(np.clip(c["score"].to_numpy() / 1000, *clip))]
    x += [(c[contrast] == lv).to_numpy(dtype=float) for lv in levels]
    if depth_matched:
        for d in DEPTH_BINS[1:]:
            col = (c["depth"] == d).to_numpy(dtype=float)
            if col.any() and not col.all():
                x.append(col)
    X = np.column_stack(x)
    y = (c["k"] / c["n"]).to_numpy()
    with warnings.catch_warnings():
        warnings.simplefilter("error", PerfectSeparationWarning)
        warnings.simplefilter("error", ConvergenceWarning)
        try:
            res = sm.GLM(y, X, family=sm.families.Binomial(), freq_weights=c["n"].to_numpy()).fit()
        except (PerfectSeparationWarning, ConvergenceWarning, np.linalg.LinAlgError, ValueError) as err:
            raise FitFailed(str(err)) from err
    coef = np.asarray(res.params)[2 : 2 + len(levels)]
    if not np.all(np.isfinite(coef)) or not getattr(res, "converged", True):
        raise FitFailed("non-finite or non-converged fit")
    return {lv: float(np.exp(b)) for lv, b in zip(levels, coef)}


def bootstrap(
    n_proteins: int,
    statistic: Callable[[np.ndarray | None], dict[str, float]],
    reps: int = 1000,
    seed: int = 20261201,
    interval: float = 0.95,
) -> BootstrapResult:
    """Protein-level Poisson bootstrap of ``statistic``.

    ``statistic(None)`` gives the point estimate; ``statistic(w)`` is called
    with one Poisson(1) weight per protein per replicate. A replicate whose
    statistic raises :class:`FitFailed` is skipped and counted.
    """
    estimate = statistic(None)
    rng = np.random.default_rng(seed)
    draws: list[dict[str, float]] = []
    skipped = 0
    for _ in range(reps):
        w = poisson_weights(n_proteins, rng)
        try:
            draws.append(statistic(w))
        except FitFailed:
            skipped += 1
    alpha = (1 - interval) / 2 * 100
    lo, hi = {}, {}
    for key in estimate:
        vals = np.array([d[key] for d in draws if key in d and np.isfinite(d[key])])
        lo[key], hi[key] = (np.percentile(vals, [alpha, 100 - alpha]) if len(vals) else (np.nan, np.nan))
        lo[key], hi[key] = float(lo[key]), float(hi[key])
    return BootstrapResult(estimate, lo, hi, skipped, reps)


def auroc(cells_df: pd.DataFrame, group: str) -> float:
    """Weighted AUROC of score against true among listed pairs of one study group ("all" for every pair).

    Rank-sum form with ties counted as one half.
    """
    c = cells_df if group == "all" else cells_df[cells_df["group"] == group]
    by = c.groupby("score")[["n", "k"]].sum().sort_index()
    pos = by["k"].to_numpy()
    neg = (by["n"] - by["k"]).to_numpy()
    P, N = pos.sum(), neg.sum()
    if P == 0 or N == 0:
        return float("nan")
    neg_below = np.concatenate([[0], np.cumsum(neg)[:-1]])
    return float((pos * (neg_below + 0.5 * neg)).sum() / (P * N))
