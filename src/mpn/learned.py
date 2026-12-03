"""A learned combination of STRING's channel scores, graded like the STRING score.

Design and predictions: ``docs/learned-design.md``.

Three scores are compared on the listed pairs of one reference:

- ``string``: the STRING score without database evidence;
- ``recalibrated``: a logistic regression on logit(STRING score), which keeps
  STRING's ranking and only refits its scale to the reference;
- ``learned``: gradient-boosted trees on the channel scores, monotone in
  every channel.

Proteins, not pairs, are split into folds. A pair is scored by a model
trained only on pairs in which neither protein shares a fold with either of
its proteins, so no prediction comes from a model that has seen one of the
pair's proteins. Predictions are truncated to the 1-999 integer scale and
graded with the cell statistics of :mod:`mpn.calibration`.
"""

from __future__ import annotations

from collections.abc import Iterator

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

from mpn.analysis import Prepared, prepare
from mpn.calibration import FitFailed, auroc, bootstrap, cells, fit_same_score, pair_weights, reliability
from mpn.references import Reference
from mpn.scores import SCORE_FLOOR

SCORES = ("string", "recalibrated", "learned")
MEASURES = ("average_precision", "auroc", "brier")
DIFFERENCES = (("learned", "string"), ("learned", "recalibrated"), ("recalibrated", "string"))
# Fixed in docs/learned-design.md; not tuned.
GBM_PARAMS = dict(max_iter=200, learning_rate=0.1, max_leaf_nodes=31, early_stopping=False)
CLIP = (0.001, 0.999)
EDGES = tuple(range(0, 1001, 100))
METRIC_COLUMNS = ["score", "measure", "estimate", "lo", "hi"]
OR_COLUMNS = ["score", "level", "estimate", "lo", "hi", "depth_matched", "skipped", "reps"]


# --------------------------------------------------------------------- splits


def protein_folds(n_proteins: int, k: int, seed: int) -> np.ndarray:
    """A fold (0..k-1) per protein, in equal shares, shuffled."""
    folds = (np.arange(n_proteins) % k).astype(np.int8)
    np.random.default_rng(seed).shuffle(folds)
    return folds


def splits(fold_i: np.ndarray, fold_j: np.ndarray, k: int) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """(train, test) pair masks, one per unordered pair of folds (f, g).

    Test pairs have their proteins in exactly the folds f and g; training
    pairs have neither protein in f or g. Every pair is a test pair once.
    """
    lo, hi = np.minimum(fold_i, fold_j), np.maximum(fold_i, fold_j)
    for f in range(k):
        for g in range(f, k):
            test = (lo == f) & (hi == g)
            train = (lo != f) & (lo != g) & (hi != f) & (hi != g)
            yield train, test


# --------------------------------------------------------------------- models


def to_score(p: np.ndarray) -> np.ndarray:
    """A probability as an integer score, truncated like STRING's and kept within 1-999."""
    return np.clip(np.floor(p * 1000 + 1e-9), 1, 999).astype(np.int16)


def _logit_score(score: np.ndarray) -> np.ndarray:
    p = np.clip(score / 1000.0, *CLIP)
    return np.log(p / (1 - p)).reshape(-1, 1)


def fit_recalibrated(score: np.ndarray, true: np.ndarray) -> LogisticRegression:
    """Logistic regression of the label on logit(score), without a penalty."""
    return LogisticRegression(C=np.inf).fit(_logit_score(score), true)


def fit_learned(x: np.ndarray, true: np.ndarray, seed: int) -> HistGradientBoostingClassifier:
    """Gradient-boosted trees on the channel scores; more evidence never lowers the score."""
    model = HistGradientBoostingClassifier(monotonic_cst=[1] * x.shape[1], random_state=seed, **GBM_PARAMS)
    return model.fit(x, true)


def out_of_fold(x: np.ndarray, string: np.ndarray, true: np.ndarray, i: np.ndarray, j: np.ndarray,
                folds: np.ndarray, k: int, seed: int) -> tuple[dict[str, np.ndarray], list[int]]:
    """Held-out integer scores per pair for every score in ``SCORES``, and the training sizes."""
    out = {"string": string.astype(np.int16),
           "recalibrated": np.zeros(len(true), dtype=np.int16),
           "learned": np.zeros(len(true), dtype=np.int16)}
    sizes = []
    for train, test in splits(folds[i], folds[j], k):
        if not test.any():
            continue
        if true[train].all() or not true[train].any():
            raise FitFailed("a training split holds one class only")
        sizes.append(int(train.sum()))
        recal = fit_recalibrated(string[train], true[train])
        out["recalibrated"][test] = to_score(recal.predict_proba(_logit_score(string[test]))[:, 1])
        gbm = fit_learned(x[train], true[train], seed)
        out["learned"][test] = to_score(gbm.predict_proba(x[test])[:, 1])
    return out, sizes


# -------------------------------------------------------------------- measures


def ranking_and_calibration(cells_df: pd.DataFrame) -> dict[str, float]:
    """Average precision, AUROC and Brier score of one integer score, from its cells."""
    by = cells_df.groupby("score")[["n", "k"]].sum().sort_index(ascending=False)
    by = by[by["n"] > 0]  # a bootstrap replicate can give a whole score zero weight
    n, k = by["n"].to_numpy(), by["k"].to_numpy()
    total, positives = n.sum(), k.sum()
    if positives <= 0 or positives >= total:
        raise FitFailed("one class only")
    precision = np.cumsum(k) / np.cumsum(n)
    s = by.index.to_numpy() / 1000.0
    return {
        "average_precision": float((k / positives * precision).sum()),
        "auroc": auroc(cells_df, "all"),
        "brier": float((k * (1 - s) ** 2 + (n - k) * s ** 2).sum() / total),
    }


def _statistic(scores: dict[str, np.ndarray], true, group, depth, i, j):
    """Bootstrap statistic: every measure, every difference and both odds ratios, keyed ``a|b|c``."""

    def stat(w: np.ndarray | None) -> dict[str, float]:
        pw = None if w is None else pair_weights(w, i, j)
        out: dict[str, float] = {}
        for name in SCORES:
            c = cells(scores[name], true, group, depth, pw)
            for m, v in ranking_and_calibration(c).items():
                out[f"metric|{name}|{m}"] = v
            for dm in (False, True):
                for level, v in fit_same_score(c, "group", "well", dm, clip=CLIP).items():
                    out[f"or|{name}|{level}|{dm}"] = v
        for a, b in DIFFERENCES:
            for m in MEASURES:
                out[f"metric|{a} - {b}|{m}"] = out[f"metric|{a}|{m}"] - out[f"metric|{b}|{m}"]
        return out

    return stat


# ------------------------------------------------------------------------ run


def run(ref: Reference, scores: pd.DataFrame, study: pd.DataFrame, channels: list[str], k: int, reps: int,
        seed: int, score_col: str = "no_database") -> dict[str, pd.DataFrame]:
    """Tables ``metrics``, ``or``, ``reliability`` and ``counts`` for one reference."""
    cols = [f"ch_{c}" for c in channels]
    prep: Prepared = prepare(ref, scores, study, [score_col, *cols], floor=False)
    listed = prep.pairs.score[score_col] >= SCORE_FLOOR
    i, j = prep.pairs.i[listed], prep.pairs.j[listed]
    true, group, depth = prep.pairs.true[listed], prep.group[listed], prep.depth[listed]
    string = prep.pairs.score[score_col][listed]
    x = np.column_stack([prep.pairs.score[c][listed] for c in cols]).astype(np.float32)

    folds = protein_folds(prep.n_proteins, k, seed)
    held_out, sizes = out_of_fold(x, string, true, i, j, folds, k, seed)

    res = bootstrap(prep.n_proteins, _statistic(held_out, true, group, depth, i, j), reps=reps, seed=seed)
    metrics, odds = [], []
    for key, est in res.estimate.items():
        kind, name, *rest = key.split("|")
        row = {"score": name, "estimate": est, "lo": res.lo[key], "hi": res.hi[key]}
        if kind == "metric":
            metrics.append({**row, "measure": rest[0]})
        else:
            odds.append({**row, "level": rest[0], "depth_matched": rest[1] == "True",
                         "skipped": res.skipped, "reps": res.reps})

    rel = pd.concat([reliability(cells(held_out[name], true, group, depth), by=[], edges=EDGES).assign(score=name)
                     for name in SCORES], ignore_index=True)
    counts = {
        "reference": ref.name, "proteins": prep.n_proteins, "listed_pairs": int(len(true)),
        "true_pairs": int(true.sum()), "channels": ",".join(channels), "folds": k, "models": len(sizes),
        "training_pairs_min": min(sizes), "training_pairs_max": max(sizes),
        **{f"pairs_{g}": int(np.count_nonzero(group == code)) for code, g in enumerate(("little", "typical", "well"))},
    }
    return {
        "metrics": pd.DataFrame(metrics)[METRIC_COLUMNS],
        "or": pd.DataFrame(odds)[OR_COLUMNS],
        "reliability": rel[["score", "bin", "mean_score", "observed", "n", "drawn"]],
        "counts": pd.DataFrame({"key": list(counts), "value": [str(v) for v in counts.values()]}),
    }
