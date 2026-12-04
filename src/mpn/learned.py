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

Two further analyses use the same models: a transfer test, in which they
score the pairs of references they were not trained on, and a channel
importance, the drop in average precision when one channel is shuffled.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

from mpn.analysis import prepare
from mpn.calibration import FitFailed, auroc, bootstrap, cells, fit_same_score, pair_weights, reliability
from mpn.references import Reference
from mpn.scores import PRIOR, SCORE_FLOOR

SCORES = ("string", "recalibrated", "learned")
MEASURES = ("average_precision", "auroc", "brier")
DIFFERENCES = (("learned", "string"), ("learned", "recalibrated"), ("recalibrated", "string"))
# Scores whose reliance on each channel is measured, and the channels that come from papers.
IMPORTANCE_SCORES = ("string", "learned")
LITERATURE = ("experiments", "textmining")
# Fixed in docs/learned-design.md; not tuned.
GBM_PARAMS = dict(max_iter=200, learning_rate=0.1, max_leaf_nodes=31, early_stopping=False)
CLIP = (0.001, 0.999)
EDGES = tuple(range(0, 1001, 100))
METRIC_COLUMNS = ["reference", "score", "measure", "estimate", "lo", "hi"]
OR_COLUMNS = ["reference", "score", "level", "estimate", "lo", "hi", "depth_matched", "skipped", "reps"]
IMPORTANCE_COLUMNS = ["score", "channel", "estimate", "lo", "hi"]


# ---------------------------------------------------------------------- pairs


@dataclass
class PairSet:
    """The listed pairs of one reference: channel scores, STRING score, label and strata."""

    name: str
    proteins: np.ndarray  # code -> STRING ID
    i: np.ndarray
    j: np.ndarray
    x: np.ndarray  # one column per channel
    string: np.ndarray
    true: np.ndarray
    group: np.ndarray
    depth: np.ndarray

    @property
    def n_proteins(self) -> int:
        return len(self.proteins)


def pair_set(ref: Reference, scores: pd.DataFrame, study: pd.DataFrame, channels: list[str],
             score_col: str = "no_database") -> PairSet:
    cols = [f"ch_{c}" for c in channels]
    prep = prepare(ref, scores, study, [score_col, *cols], floor=False)
    m = prep.pairs.score[score_col] >= SCORE_FLOOR
    return PairSet(ref.name, prep.pairs.proteins, prep.pairs.i[m], prep.pairs.j[m],
                   np.column_stack([prep.pairs.score[c][m] for c in cols]).astype(np.float32),
                   prep.pairs.score[score_col][m], prep.pairs.true[m], prep.group[m], prep.depth[m])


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


def transfer_folds(train_proteins: np.ndarray, folds: np.ndarray, other: PairSet) -> tuple[np.ndarray, np.ndarray]:
    """Folds of the two proteins of each pair of another reference.

    A protein of the training reference keeps its fold. A protein that is not
    in the training reference was seen by no model, so it takes its partner's
    fold (fold 0 when neither protein is in the training reference).
    """
    known = pd.Series(folds, index=train_proteins).reindex(other.proteins).fillna(-1).to_numpy().astype(np.int8)
    fi, fj = known[other.i], known[other.j]
    fi = np.where(fi < 0, fj, fi)
    fj = np.where(fj < 0, fi, fj)
    return np.maximum(fi, 0), np.maximum(fj, 0)


# --------------------------------------------------------------------- models


def to_score(p: np.ndarray) -> np.ndarray:
    """A probability as an integer score, truncated like STRING's and kept within 1-999."""
    return np.clip(np.floor(p * 1000 + 1e-9), 1, 999).astype(np.int16)


def combine_channels(x: np.ndarray) -> np.ndarray:
    """STRING's combination rule applied to per-channel scores that each carry the prior."""
    s = (np.maximum(x / 1000.0, PRIOR) - PRIOR) / (1 - PRIOR)
    return to_score((1 - np.prod(1 - s, axis=1)) * (1 - PRIOR) + PRIOR)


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


@dataclass
class HeldOut:
    scores: dict[str, np.ndarray]  # score name -> held-out integer score per training-reference pair
    sizes: list[int]  # training pairs per model
    # (score name, channel index) -> the score with that channel shuffled between test pairs
    shuffled: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    transfer: dict[str, dict[str, np.ndarray]] = field(default_factory=dict)  # reference -> score name -> score


def _blank(n: int) -> dict[str, np.ndarray]:
    return {name: np.zeros(n, dtype=np.int16) for name in ("recalibrated", "learned")}


def out_of_fold(x: np.ndarray, string: np.ndarray, true: np.ndarray, i: np.ndarray, j: np.ndarray,
                folds: np.ndarray, k: int, seed: int, shuffle: bool = False,
                transfer: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] | None = None) -> HeldOut:
    """Held-out integer scores for every pair, from models that saw neither of its proteins.

    ``transfer`` maps a reference name to ``(x, string, fold_i, fold_j)`` of
    its pairs; they are scored by the same models and never trained on. With
    ``shuffle``, each channel in turn is permuted between the test pairs of a
    split and both the formula and the model are applied again.
    """
    transfer = transfer or {}
    out = HeldOut({"string": string.astype(np.int16), **_blank(len(true))}, [])
    for name, (tx, tstring, _, _) in transfer.items():
        out.transfer[name] = {"string": tstring.astype(np.int16), **_blank(len(tstring))}
    if shuffle:
        out.shuffled = {(s, c): np.zeros(len(true), dtype=np.int16) for s in IMPORTANCE_SCORES for c in range(x.shape[1])}
    rng = np.random.default_rng(seed)
    other = {name: splits(fi, fj, k) for name, (_, _, fi, fj) in transfer.items()}
    for train, test in splits(folds[i], folds[j], k):
        other_test = {name: next(it)[1] for name, it in other.items()}
        if true[train].all() or not true[train].any():
            raise FitFailed("a training split holds one class only")
        out.sizes.append(int(train.sum()))
        recal = fit_recalibrated(string[train], true[train])
        gbm = fit_learned(x[train], true[train], seed)
        targets = [(out.scores, test, x, string)]
        targets += [(out.transfer[name], other_test[name], tx, ts) for name, (tx, ts, _, _) in transfer.items()]
        for dest, mask, xs, ss in targets:
            if mask.any():
                dest["recalibrated"][mask] = to_score(recal.predict_proba(_logit_score(ss[mask]))[:, 1])
                dest["learned"][mask] = to_score(gbm.predict_proba(xs[mask])[:, 1])
        if shuffle and test.any():
            for c in range(x.shape[1]):
                xp = x[test].copy()
                xp[:, c] = rng.permutation(xp[:, c])
                out.shuffled["string", c][test] = combine_channels(xp)
                out.shuffled["learned", c][test] = to_score(gbm.predict_proba(xp)[:, 1])
    return out


# -------------------------------------------------------------------- measures


def _average_precision(n: np.ndarray, k: np.ndarray) -> float:
    """Average precision from totals per score, ordered from the highest score down."""
    keep = n > 0  # a bootstrap replicate can give a whole score zero weight
    n, k = n[keep], k[keep]
    positives = k.sum()
    if positives <= 0 or positives >= n.sum():
        raise FitFailed("one class only")
    return float((k / positives * (np.cumsum(k) / np.cumsum(n))).sum())


def average_precision(score: np.ndarray, true: np.ndarray, pair_w: np.ndarray | None = None) -> float:
    """Average precision of an integer score, ties counted as one threshold."""
    s = score.astype(np.int64)
    n = np.bincount(s, weights=pair_w, minlength=1001)
    k = np.bincount(s[true], weights=None if pair_w is None else pair_w[true], minlength=1001)
    return _average_precision(n[::-1], k[::-1])


def ranking_and_calibration(cells_df: pd.DataFrame) -> dict[str, float]:
    """Average precision, AUROC and Brier score of one integer score, from its cells."""
    by = cells_df.groupby("score")[["n", "k"]].sum().sort_index(ascending=False)
    by = by[by["n"] > 0]
    n, k = by["n"].to_numpy(), by["k"].to_numpy()
    s = by.index.to_numpy() / 1000.0
    return {
        "average_precision": _average_precision(n, k),
        "auroc": auroc(cells_df, "all"),
        "brier": float((k * (1 - s) ** 2 + (n - k) * s ** 2).sum() / n.sum()),
    }


def _statistic(scores: dict[str, np.ndarray], p: PairSet):
    """Bootstrap statistic: every measure, every difference and both odds ratios, keyed ``a|b|c``."""

    def stat(w: np.ndarray | None) -> dict[str, float]:
        pw = None if w is None else pair_weights(w, p.i, p.j)
        out: dict[str, float] = {}
        for name in SCORES:
            c = cells(scores[name], p.true, p.group, p.depth, pw)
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


def _importance_statistic(base: dict[str, np.ndarray], shuffled: dict[tuple[str, int], np.ndarray],
                          channels: list[str], p: PairSet):
    """Bootstrap statistic: the drop in average precision per channel, and the literature share."""

    def stat(w: np.ndarray | None) -> dict[str, float]:
        pw = None if w is None else pair_weights(w, p.i, p.j).astype(np.float64)
        out: dict[str, float] = {}
        for name in IMPORTANCE_SCORES:
            full = average_precision(base[name], p.true, pw)
            drops = {ch: full - average_precision(shuffled[name, c], p.true, pw) for c, ch in enumerate(channels)}
            total = sum(drops.values())
            if total <= 0:
                raise FitFailed("no channel carries signal")
            out.update({f"{name}|{ch}": v for ch, v in drops.items()})
            out[f"{name}|literature_share"] = sum(drops[ch] for ch in LITERATURE if ch in drops) / total
        a, b = IMPORTANCE_SCORES[::-1]
        out[f"{a} - {b}|literature_share"] = out[f"{a}|literature_share"] - out[f"{b}|literature_share"]
        return out

    return stat


# ------------------------------------------------------------------------ run


def _graded(scores: dict[str, np.ndarray], p: PairSet, reps: int, seed: int) -> dict[str, pd.DataFrame]:
    res = bootstrap(p.n_proteins, _statistic(scores, p), reps=reps, seed=seed)
    metrics, odds = [], []
    for key, est in res.estimate.items():
        kind, name, *rest = key.split("|")
        row = {"reference": p.name, "score": name, "estimate": est, "lo": res.lo[key], "hi": res.hi[key]}
        if kind == "metric":
            metrics.append({**row, "measure": rest[0]})
        else:
            odds.append({**row, "level": rest[0], "depth_matched": rest[1] == "True",
                         "skipped": res.skipped, "reps": res.reps})
    rel = pd.concat([reliability(cells(scores[name], p.true, p.group, p.depth), by=[], edges=EDGES)
                     .assign(score=name, reference=p.name) for name in SCORES], ignore_index=True)
    return {"metrics": pd.DataFrame(metrics)[METRIC_COLUMNS], "or": pd.DataFrame(odds)[OR_COLUMNS],
            "reliability": rel[["reference", "score", "bin", "mean_score", "observed", "n", "drawn"]]}


def _counts(p: PairSet, extra: dict) -> pd.DataFrame:
    d = {"proteins": p.n_proteins, "listed_pairs": len(p.true), "true_pairs": int(p.true.sum()),
         **{f"pairs_{g}": int(np.count_nonzero(p.group == code)) for code, g in enumerate(("little", "typical", "well"))},
         **extra}
    return pd.DataFrame({"reference": p.name, "key": list(d), "value": [str(v) for v in d.values()]})


def run(ref: Reference, scores: pd.DataFrame, study: pd.DataFrame, channels: list[str], k: int, reps: int,
        seed: int, transfer: list[Reference] | None = None, score_col: str = "no_database") -> dict[str, pd.DataFrame]:
    """Tables ``metrics``, ``or``, ``reliability``, ``importance`` and ``counts``.

    Models are trained on ``ref`` only. The references in ``transfer`` are
    graded with those models and appear in every table but ``importance``.
    """
    p = pair_set(ref, scores, study, channels, score_col)
    others = [pair_set(r, scores, study, channels, score_col) for r in transfer or []]
    folds = protein_folds(p.n_proteins, k, seed)
    held = out_of_fold(p.x, p.string, p.true, p.i, p.j, folds, k, seed, shuffle=True,
                       transfer={o.name: (o.x, o.string, *transfer_folds(p.proteins, folds, o)) for o in others})

    parts = [_graded(held.scores, p, reps, seed), *[_graded(held.transfer[o.name], o, reps, seed) for o in others]]
    tables = {t: pd.concat([part[t] for part in parts], ignore_index=True) for t in ("metrics", "or", "reliability")}

    recombined = combine_channels(p.x)
    base = {"string": recombined, "learned": held.scores["learned"]}
    res = bootstrap(p.n_proteins, _importance_statistic(base, held.shuffled, channels, p), reps=reps, seed=seed)
    tables["importance"] = pd.DataFrame(
        [{"score": key.split("|")[0], "channel": key.split("|")[1], "estimate": est, "lo": res.lo[key],
          "hi": res.hi[key]} for key, est in res.estimate.items()])[IMPORTANCE_COLUMNS]

    seen = set(p.proteins)
    tables["counts"] = pd.concat([
        _counts(p, {"channels": ",".join(channels), "folds": k, "models": len(held.sizes),
                    "training_pairs_min": min(held.sizes), "training_pairs_max": max(held.sizes),
                    "recombined_within_2_of_string": float(np.mean(np.abs(recombined.astype(int) - p.string) <= 2))}),
        *[_counts(o, {"proteins_in_training_reference": len(seen & set(o.proteins))}) for o in others],
    ], ignore_index=True)
    return tables
