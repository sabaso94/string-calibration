"""A per-study-group correction of drifting channels, recombined with STRING's rule.

For each channel whose score drifts between study groups, one binomial GLM is
fitted on that channel's own score:

    logit P(true) = a + b*logit(s) + sum_g (c_g + d_g*logit(s)) * [group = g]

with the typical group as reference level. Mapping each group onto the typical
curve gives logit(s') = alpha_g + beta_g*logit(s), with alpha_g = c_g / b and
beta_g = 1 + d_g / b: a group-g pair gets the score a typical pair would need
for the same confirmation rate. The typical group is the identity anchor
(alpha = 0, beta = 1), and pairs of proteins without a study group are never
changed. The adjusted channel scores are then recombined with STRING's rule.
If no single channel accounts for a gap, the same correction is applied to the
recomputed combined score instead (key ``"combined"``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm

from mpn.calibration import CLIP, FitFailed, cells
from mpn.scores import SCORE_FLOOR, recombine

ANCHOR = "typical"
IDENTITY = (0.0, 1.0)
KEGG_TOLERANCE = 0.005
MIN_SLOPE = 0.25
_EPS = 1e-9


def protein_folds(proteins: np.ndarray, k: int = 5, seed: int = 20261201) -> np.ndarray:
    """A fold (0..k-1) per protein, balanced, from a fixed permutation."""
    order = np.random.default_rng(seed).permutation(len(proteins))
    folds = np.empty(len(proteins), dtype=np.int8)
    folds[order] = np.arange(len(proteins)) % k
    return folds


def within_fold_mask(i: np.ndarray, j: np.ndarray, folds: np.ndarray, fold: int, train: bool) -> np.ndarray:
    """Pairs with both proteins outside ``fold`` (train) or both inside it (test); cross pairs are dropped."""
    fi, fj = folds[i], folds[j]
    return ((fi != fold) & (fj != fold)) if train else ((fi == fold) & (fj == fold))


def _logit(p: np.ndarray) -> np.ndarray:
    return np.log(p / (1 - p))


def _sigmoid(x: np.ndarray) -> np.ndarray:
    return 1 / (1 + np.exp(-x))


def fit_correction(channel_score: np.ndarray, true: np.ndarray, group: np.ndarray,
                   depth: np.ndarray | None = None) -> dict[str, tuple[float, float]]:
    """group -> (alpha, beta) mapping each group's curve onto the typical group's.

    With ``depth`` (depth-bin codes), the GLM also has depth-bin main effects,
    so the correction removes the depth-matched gap the headline measures; only
    the group terms are applied. A fit that does not converge, separates, or
    whose common slope ``b`` is below ``MIN_SLOPE`` raises ``FitFailed``: a
    score that barely ranks pairs cannot be mapped from one group to another.
    """
    import warnings

    from statsmodels.tools.sm_exceptions import ConvergenceWarning, PerfectSeparationWarning

    d = np.zeros(len(channel_score), dtype=np.int8) if depth is None else depth
    c = cells(channel_score, true, group, d)
    c = c[c.group.isin(["little", "typical", "well"]) & (c.n > 0)]
    others = [g for g in ("little", "well") if c.loc[c.group == g, "n"].sum() > 0]
    if c.loc[c.group == ANCHOR, "n"].sum() <= 0:
        raise FitFailed("typical group has no pairs")
    ls = _logit(np.clip(c["score"].to_numpy() / 1000, *CLIP))
    cols = [np.ones(len(c)), ls]
    for g in others:
        dg = (c.group == g).to_numpy(dtype=float)
        cols += [dg, dg * ls]
    for bin_label in ("2-3", "4+"):
        col = (c.depth == bin_label).to_numpy(dtype=float)
        if col.any() and not col.all():
            cols.append(col)
    X = np.column_stack(cols)
    with warnings.catch_warnings():
        warnings.simplefilter("error", PerfectSeparationWarning)
        warnings.simplefilter("error", ConvergenceWarning)
        try:
            res = sm.GLM((c.k / c.n).to_numpy(), X, family=sm.families.Binomial(), freq_weights=c.n.to_numpy()).fit()
        except (PerfectSeparationWarning, ConvergenceWarning, np.linalg.LinAlgError, ValueError) as err:
            raise FitFailed(str(err)) from err
    p = np.asarray(res.params)
    b = p[1]
    if not np.all(np.isfinite(p)) or b < MIN_SLOPE:
        raise FitFailed(f"common slope {b:.3f} below {MIN_SLOPE}: the score does not rank pairs well enough")
    out = {ANCHOR: IDENTITY}
    for k, g in enumerate(others):
        cg, dg = p[2 + 2 * k], p[3 + 2 * k]
        out[g] = (float(cg / b), float(1 + dg / b))
    for g in ("little", "well"):
        out.setdefault(g, IDENTITY)
    return out


def _apply(scores_1000: np.ndarray, params: dict[str, tuple[float, float]], labels: np.ndarray) -> np.ndarray:
    """Map scores (0-1000) of listed pairs through each group's (alpha, beta)."""
    out = scores_1000.astype(np.float64) / 1000
    for g, (a, b) in params.items():
        if g == ANCHOR or (a, b) == IDENTITY:
            continue
        m = (labels == g) & (scores_1000 >= SCORE_FLOOR)
        out[m] = _sigmoid(a + b * _logit(np.clip(out[m], *CLIP)))
    return np.floor(np.clip(out, 0, 0.999) * 1000 + _EPS).astype(np.int16)


def adjusted_scores(df: pd.DataFrame, params: dict, labels: np.ndarray, groups, drop: tuple[str, ...] = ()) -> np.ndarray:
    """Combined score after the correction ``params`` ({channel or "combined": {group: (alpha, beta)}}).

    ``labels`` gives each row's study group ("little", "typical", "well" or
    "none"). A channel's adjusted score replaces its direct evidence column and
    its transferred column is set to 0, which reproduces the adjusted channel
    score under STRING's rule. Channel scores below 150 are left as they are,
    since the correction is fitted on listed pairs only.
    """
    labels = np.asarray(labels, dtype=object)
    work = df
    channel_params = {k: v for k, v in params.items() if k != "combined"}
    if channel_params:
        work = df.copy()
        for ch, p in channel_params.items():
            (group,) = [g for g in groups if g[0] == ch]
            own = recombine(df, [group])
            new = _apply(own, p, labels)
            changed = new != own
            work[group[0]] = np.where(changed, new, df[group[0]]).astype(np.int16)
            for col in group[1:]:
                work[col] = np.where(changed, 0, df[col]).astype(np.int16)
    combined = recombine(work, groups, drop=drop)
    if "combined" in params:
        combined = _apply(combined, params["combined"], labels)
    return combined


def drifting_channels(or_table: pd.DataFrame) -> list[str]:
    """Channels whose depth-matched little-vs-well interval excludes 1."""
    t = or_table[(or_table.depth_matched.astype(bool)) & (or_table.level == "little")]
    drift = t[(t.hi < 1) | (t.lo > 1)]
    return sorted(drift.channel.unique())


def choose_target(drifting: list[str], headline: dict) -> list[str]:
    """What to correct: the drifting channels; else the combined score if the headline gap is real; else nothing."""
    if drifting:
        return list(drifting)
    if headline["hi"] < 1 or headline["lo"] > 1:
        return ["combined"]
    return []


def calibration_error(rel: pd.DataFrame) -> float:
    """Count-weighted mean |observed - mean score| over drawn bins."""
    d = rel[rel.drawn.astype(bool)]
    return float((d.n * (d.observed - d.mean_score).abs()).sum() / d.n.sum())


@dataclass(frozen=True)
class AcceptanceReport:
    gap_before: float
    gap_after: float
    kegg_error_before: float
    kegg_error_after: float
    gap_shrinks: bool
    kegg_not_worse: bool

    @property
    def passed(self) -> bool:
        return self.gap_shrinks and self.kegg_not_worse


def accept(before: dict, after: dict, kegg_before: pd.DataFrame, kegg_after: pd.DataFrame,
           level: str = "little") -> AcceptanceReport:
    """The gap on the second reference shrinks and KEGG calibration does not get worse."""
    gb, ga = abs(np.log(before[level])), abs(np.log(after[level]))
    eb, ea = calibration_error(kegg_before), calibration_error(kegg_after)
    return AcceptanceReport(float(gb), float(ga), eb, ea, bool(ga < gb), bool(ea <= eb + KEGG_TOLERANCE))


# ------------------------------------------------------------ validation run
#
# The pipeline works on each channel's own score (columns ``ch_<channel>``,
# kept unfloored); recombining them with one single-column group per channel
# reproduces STRING's combination of the direct and transferred columns.


def channel_groups(network_groups) -> tuple[tuple[str, ...], ...]:
    return tuple((f"ch_{g[0]}",) for g in network_groups)


def _labels(prep) -> np.ndarray:
    from mpn.calibration import GROUP_LABELS

    return GROUP_LABELS[prep.group.astype(np.int64) + 1]


def _frame(prep, cols: list[str], mask: np.ndarray) -> pd.DataFrame:
    return pd.DataFrame({c: prep.pairs.score[c][mask] for c in cols})


def recombined(prep, ch_groups, params: dict, labels: np.ndarray, mask: np.ndarray, drop=()) -> np.ndarray:
    """Floored combined score (0 below 150) of the pairs in ``mask`` after ``params``."""
    cols = [g[0] for g in ch_groups]
    s = adjusted_scores(_frame(prep, cols, mask), {f"ch_{k}" if k != "combined" else k: v for k, v in params.items()},
                        labels[mask], ch_groups, drop=drop)
    return np.where(s >= SCORE_FLOOR, s, 0).astype(np.int16)


def fit_params(prep, targets: list[str], base: np.ndarray, mask: np.ndarray) -> dict:
    """Correction parameters for each target, fitted on the pairs in ``mask``."""
    out = {}
    for t in targets:
        if t == "combined":
            s = base[mask]
        else:
            raw = prep.pairs.score[f"ch_{t}"][mask]
            s = np.where(raw >= SCORE_FLOOR, raw, 0).astype(np.int16)
        out[t] = fit_correction(s, prep.pairs.true[mask], prep.group[mask], prep.depth[mask])
    return out


def _or(prep, score: np.ndarray, mask: np.ndarray, reps: int, seed: int) -> dict:
    from mpn.calibration import bootstrap, fit_same_score, pair_weights

    m = mask & (score > 0)
    i, j, s, t, g, d = prep.pairs.i[m], prep.pairs.j[m], score[m], prep.pairs.true[m], prep.group[m], prep.depth[m]

    def stat(w):
        pw = None if w is None else pair_weights(w, i, j)
        return fit_same_score(cells(s, t, g, d, pw), "group", "well", True)

    r = bootstrap(prep.n_proteins, stat, reps=reps, seed=seed)
    return {"estimate": r.estimate["little"], "lo": r.lo["little"], "hi": r.hi["little"], "skipped": r.skipped}


def _reliability(prep, score: np.ndarray, mask: np.ndarray, by_group: bool) -> pd.DataFrame:
    from mpn.calibration import reliability

    c = cells(score[mask], prep.pairs.true[mask], prep.group[mask], prep.depth[mask])
    return reliability(c, by=["group"]) if by_group else reliability(c, by=[]).assign(group="all")


def run_fix(fit, second, check, network_groups, targets: list[str], drop_fit=(), drop_second=(), drop_check=(),
            reps: int = 1000, seed: int = 20261201, k: int = 5) -> dict:
    """Cross-fitted validation of a correction, its acceptance checks and the final parameters.

    ``fit``, ``second`` and ``check`` are prepared references (fit reference,
    second reference, absolute check), each with unfloored ``ch_*`` columns.
    Returns ``params`` (empty unless accepted), ``rejected`` (params that
    failed acceptance), ``or`` and ``reliability`` tables, and a ``report``.
    """
    ch_groups = channel_groups(network_groups)
    report: dict = {"targets": ",".join(targets) or "none"}
    if not targets:
        report["outcome"] = "no gap and no drifting channel: no correction"
        return {"params": {}, "rejected": {}, "or": pd.DataFrame(), "reliability": pd.DataFrame(), "report": report}

    labels = _labels(fit)
    everything = np.ones(len(fit.pairs), dtype=bool)
    base = recombined(fit, ch_groups, {}, labels, everything, drop_fit)

    # Targets whose correction cannot be fitted on all pairs are dropped before cross-fitting.
    params, failed = {}, []
    for t in targets:
        try:
            params.update(fit_params(fit, [t], base, everything))
        except FitFailed as err:
            failed.append(f"{t} ({err})")
    targets = [t for t in targets if t in params]
    report["targets_not_fitted"] = "; ".join(failed) or "none"
    report["targets"] = ",".join(targets) or "none"
    if not targets:
        report["outcome"] = "no target could be fitted: no correction"
        return {"params": {}, "rejected": {}, "or": pd.DataFrame(), "reliability": pd.DataFrame(), "report": report}
    for t, p in params.items():
        own = base if t == "combined" else fit.pairs.score[f"ch_{t}"]
        for g in ("little", "well"):
            report[f"pairs_{t}_{g}"] = int(np.count_nonzero((own >= SCORE_FLOOR) & (labels == g)))
            grid = np.array([150, 400, 700, 900], dtype=np.int16)
            mapped = _apply(grid, {g: p[g]}, np.array([g] * 4, dtype=object))
            report[f"mapped_{t}_{g}"] = ", ".join(f"{a}→{b}" for a, b in zip(grid, mapped))
    folds = protein_folds(fit.pairs.proteins, k, seed)
    after = np.zeros(len(fit.pairs), dtype=np.int16)
    tested = np.zeros(len(fit.pairs), dtype=bool)
    for f in range(k):
        train = within_fold_mask(fit.pairs.i, fit.pairs.j, folds, f, train=True)
        test = within_fold_mask(fit.pairs.i, fit.pairs.j, folds, f, train=False)
        params_f = fit_params(fit, targets, base, train)
        after[test] = recombined(fit, ch_groups, params_f, labels, test, drop_fit)
        tested |= test
    report["held_out_pairs"] = int(tested.sum())
    report["cross_fold_pairs_dropped"] = int((~tested).sum())

    def apply(prep, drop):
        lab = _labels(prep)
        allp = np.ones(len(prep.pairs), dtype=bool)
        return allp, recombined(prep, ch_groups, {}, lab, allp, drop), recombined(prep, ch_groups, params, lab, allp, drop)

    s_all, s_before, s_after = apply(second, drop_second)
    c_all, c_before, c_after = apply(check, drop_check)

    or_rows, rel = [], []
    for stage, prep, mask, before_s, after_s in (
        ("held_out_folds", fit, tested, base, after),
        ("second_reference", second, s_all, s_before, s_after),
    ):
        for version, s in (("before", before_s), ("after", after_s)):
            or_rows.append({"stage": stage, "version": version, "reference": prep.ref.name,
                            **_or(prep, s, mask, reps, seed)})
            rel.append(_reliability(prep, s, mask, by_group=True).assign(stage=stage, version=version))
    for version, s in (("before", c_before), ("after", c_after)):
        rel.append(_reliability(check, s, c_all, by_group=False).assign(stage="absolute_check", version=version))
    or_df = pd.DataFrame(or_rows)
    rel_df = pd.concat(rel, ignore_index=True)

    sec = or_df[or_df.stage == "second_reference"].set_index("version")["estimate"]
    chk = rel_df[rel_df.stage == "absolute_check"]
    acc = accept({"little": sec["before"]}, {"little": sec["after"]},
                 chk[chk.version == "before"], chk[chk.version == "after"])
    report.update({
        "second_reference": second.ref.name, "absolute_check": check.ref.name,
        "gap_before": acc.gap_before, "gap_after": acc.gap_after,
        "abs_error_before": acc.kegg_error_before, "abs_error_after": acc.kegg_error_after,
        "gap_shrinks": acc.gap_shrinks, "absolute_not_worse": acc.kegg_not_worse, "accepted": acc.passed,
        "outcome": "accepted: shipped" if acc.passed else "rejected: not shipped",
    })
    shipped = {t: {g: list(v) for g, v in p.items()} for t, p in params.items()}
    return {"params": shipped if acc.passed else {}, "rejected": {} if acc.passed else shipped,
            "or": or_df, "reliability": rel_df, "report": report}


def headline_row(or_table: pd.DataFrame, level: str = "little") -> dict:
    """The depth-matched ``level`` row of a study-group odds-ratio table."""
    r = or_table[(or_table.level == level) & or_table.depth_matched.astype(bool)]
    if r.empty:
        return {"estimate": np.nan, "lo": np.nan, "hi": np.nan}
    return r.iloc[0][["estimate", "lo", "hi"]].astype(float).to_dict()


def fix_target(target: dict, refs: dict, scores: pd.DataFrame, study: pd.DataFrame, channel_or: pd.DataFrame,
               headline_or: pd.DataFrame, reps: int, seed: int, k: int) -> dict:
    """Choose what to correct for one organism and network, then validate it with :func:`run_fix`."""
    from mpn.analysis import NETWORK_GROUPS, prepare

    groups = NETWORK_GROUPS[target["network"]]
    cols = [f"ch_{g[0]}" for g in groups]
    drifting = drifting_channels(channel_or) if len(channel_or) else []
    head = headline_row(headline_or)
    targets = choose_target(drifting, head) if np.isfinite(head["lo"]) else list(drifting)
    preps = {role: prepare(refs[target[role]], scores, study, cols, floor=False) for role in ("fit", "second", "check")}
    drop = {role: ("ch_database",) if target[f"{role}_score"] == "no_database" else () for role in ("fit", "second", "check")}
    out = run_fix(preps["fit"], preps["second"], preps["check"], groups, targets,
                  drop_fit=drop["fit"], drop_second=drop["second"], drop_check=drop["check"], reps=reps, seed=seed, k=k)
    out["report"].update({"drifting_channels": ",".join(drifting) or "none",
                          "headline_estimate": head["estimate"], "headline_lo": head["lo"], "headline_hi": head["hi"]})
    return out
