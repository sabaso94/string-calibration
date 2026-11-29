import numpy as np
import pandas as pd
import pytest

from mpn.calibration import cells, fit_same_score
from mpn.fix import (
    accept,
    adjusted_scores,
    calibration_error,
    choose_target,
    drifting_channels,
    fit_correction,
    protein_folds,
    within_fold_mask,
)
from mpn.scores import FUNCTIONAL_GROUPS

LEVELS = np.array(["little", "typical", "well"])


def _sigmoid(x):
    return 1 / (1 + np.exp(-x))


def _logit(p):
    return np.log(p / (1 - p))


def test_folds_disjoint():
    rng = np.random.default_rng(0)
    folds = protein_folds(np.arange(1000), k=5, seed=20261201)
    assert sorted(np.unique(folds)) == [0, 1, 2, 3, 4]
    assert np.bincount(folds).tolist() == [200] * 5
    i = rng.integers(0, 1000, 50_000)
    j = rng.integers(0, 1000, 50_000)
    for f in range(5):
        train = within_fold_mask(i, j, folds, f, train=True)
        test = within_fold_mask(i, j, folds, f, train=False)
        assert not (train & test).any()
        assert not np.isin(np.concatenate([i[train], j[train]]), np.flatnonzero(folds == f)).any()
        assert (folds[i[test]] == f).all() and (folds[j[test]] == f).all()


def _drifted(n=300_000, alpha_little=-0.7, seed=2):
    """Channel scores calibrated for typical and well pairs; little pairs drift by alpha."""
    rng = np.random.default_rng(seed)
    group = rng.choice([0, 1, 2], size=n, p=[0.25, 0.5, 0.25]).astype(np.int8)
    score = rng.integers(150, 1000, n).astype(np.int16)
    true = rng.random(n) < _sigmoid(_logit(score / 1000) + alpha_little * (group == 0))
    return score, true, group


def test_typical_is_identity():
    score, true, group = _drifted()
    params = fit_correction(score, true, group)
    assert params["typical"] == (0.0, 1.0)
    assert set(params) == {"little", "typical", "well"}


def test_correction_removes_simulated_drift():
    score, true, group = _drifted()
    depth = np.zeros(len(score), dtype=np.int8)
    before = fit_same_score(cells(score, true, group, depth), "group", "typical", False)["little"]
    assert before < 0.6
    params = fit_correction(score, true, group)
    a, b = params["little"]
    fixed = score.astype(float) / 1000
    m = group == 0
    fixed[m] = _sigmoid(a + b * _logit(np.clip(fixed[m], 0.15, 0.999)))
    fixed = np.clip(np.round(fixed * 1000), 150, 999).astype(np.int16)
    after = fit_same_score(cells(fixed, true, group, depth), "group", "typical", False)["little"]
    assert 0.9 <= after <= 1.1


def _links(rows):
    cols = sorted({c for g in FUNCTIONAL_GROUPS for c in g})
    df = pd.DataFrame(0, index=range(len(rows)), columns=["protein1", "protein2", *cols], dtype=np.int16)
    df["protein1"] = [f"9606.A{k}" for k in range(len(rows))]
    df["protein2"] = [f"9606.B{k}" for k in range(len(rows))]
    for k, row in enumerate(rows):
        for c, v in row.items():
            df.loc[k, c] = v
    return df


def test_group_minus_one_untouched():
    df = _links([{"textmining": 600, "textmining_transferred": 200, "experiments": 300}] * 4)
    params = {"textmining": {"little": (1.0, 1.0), "typical": (0.0, 1.0), "well": (-1.0, 1.0)}}
    groups = np.array(["none", "typical", "little", "well"], dtype=object)
    out = adjusted_scores(df, params, groups, FUNCTIONAL_GROUPS)
    from mpn.scores import recombine

    base = recombine(df, FUNCTIONAL_GROUPS)
    assert out[0] == base[0] and out[1] == base[1]
    assert out[2] > base[2] and out[3] < base[3]


def test_identity_when_params_empty():
    df = _links([{"textmining": 600, "experiments": 300}, {"database": 900}])
    from mpn.scores import recombine

    groups = np.array(["little", "well"], dtype=object)
    assert (adjusted_scores(df, {}, groups, FUNCTIONAL_GROUPS) == recombine(df, FUNCTIONAL_GROUPS)).all()


def test_combined_correction_and_drop():
    df = _links([{"textmining": 600, "database": 900}])
    params = {"combined": {"little": (0.5, 1.0), "typical": (0.0, 1.0), "well": (0.0, 1.0)}}
    out = adjusted_scores(df, params, np.array(["little"], dtype=object), FUNCTIONAL_GROUPS,
                          drop=("database", "database_transferred"))
    from mpn.scores import recombine

    base = recombine(df, FUNCTIONAL_GROUPS, drop=("database", "database_transferred"))[0] / 1000
    assert out[0] == int(np.floor(_sigmoid(0.5 + _logit(base)) * 1000 + 1e-9))


def _or_table(rows):
    return pd.DataFrame(rows, columns=["channel", "level", "estimate", "lo", "hi", "depth_matched"])


def test_drifting_channels():
    t = _or_table([
        ("textmining", "little", 0.6, 0.5, 0.7, True),   # drifts
        ("textmining", "little", 0.6, 0.5, 0.7, False),  # plain model ignored
        ("experiments", "little", 0.95, 0.8, 1.1, True),  # interval holds 1
        ("coexpression", "typical", 0.6, 0.5, 0.7, True),  # not the little level
        ("fusion", "little", 1.5, 1.2, 1.9, True),  # drifts upwards
    ])
    assert drifting_channels(t) == ["fusion", "textmining"]


def test_fallback_combined():
    headline = {"estimate": 0.7, "lo": 0.6, "hi": 0.8}
    assert choose_target([], headline) == ["combined"]


def test_empty_when_no_gap():
    headline = {"estimate": 0.97, "lo": 0.9, "hi": 1.05}
    assert choose_target([], headline) == []
    assert choose_target(["textmining"], headline) == ["textmining"]


def _rel(rows):
    return pd.DataFrame(rows, columns=["mean_score", "observed", "n", "drawn"])


def test_calibration_error_weighted_drawn_bins():
    rel = _rel([(0.5, 0.4, 100, True), (0.8, 0.8, 300, True), (0.9, 0.0, 50, False)])
    assert calibration_error(rel) == pytest.approx(0.1 * 100 / 400)


def test_accept():
    kegg = _rel([(0.5, 0.45, 100, True)])
    kegg_worse = _rel([(0.5, 0.40, 100, True)])
    ok = accept({"little": 0.7}, {"little": 0.9}, kegg, kegg)
    assert ok.gap_shrinks and ok.kegg_not_worse and ok.passed
    assert not accept({"little": 0.7}, {"little": 0.6}, kegg, kegg).passed
    assert not accept({"little": 0.7}, {"little": 1.2}, kegg, kegg_worse).passed
    assert accept({"little": 1.4}, {"little": 1.1}, kegg, kegg).gap_shrinks


def _synthetic_prepared(seed, drift=1.2, n_proteins=600):
    """A reference over n proteins; textmining over-scores unsupported pairs of little-studied proteins."""
    from mpn.analysis import prepare
    from mpn.ids import MappingReport
    from mpn.references import Reference

    rng = np.random.default_rng(seed)
    prots = [f"9606.P{k:04d}" for k in range(n_proteins)]
    sets = {f"s{m}": frozenset(rng.choice(prots, 12, replace=False)) for m in range(150)}
    ref = Reference("toy", 9606, "functional", "independent", sets, {}, MappingReport(0, 0, 0))
    study = pd.DataFrame({"protein": prots, "focused": np.arange(n_proteins), "raw": np.arange(n_proteins)})
    study["group_focused"] = np.where(study.focused < n_proteins * 0.25, "little",
                                      np.where(study.focused >= n_proteins * 0.75, "well", "typical"))
    study["group_raw"] = study["group_focused"]
    blank = prepare(ref, pd.DataFrame(columns=["protein1", "protein2", "recomputed"]), study, ["recomputed"])
    i, j, true = blank.pairs.i, blank.pairs.j, blank.pairs.true
    little = blank.group == 0
    z = rng.normal(np.where(true, 1.0, -1.0) + drift * (little & ~true), 1.0)
    tm = np.clip(np.round(1000 / (1 + np.exp(-z))), 0, 999).astype(np.int16)
    tm[tm < 150] = 0
    cols = {c: np.zeros(len(i), dtype=np.int16) for c in ("ch_neighborhood", "ch_fusion", "ch_cooccurence",
                                                        "ch_coexpression", "ch_experiments", "ch_database")}
    scores = pd.DataFrame({"protein1": blank.pairs.proteins[i], "protein2": blank.pairs.proteins[j],
                           "ch_textmining": tm, **cols})
    scores["recomputed"] = scores["ch_textmining"]
    chans = [c for c in scores.columns if c.startswith("ch_")]
    return prepare(ref, scores[tm > 0], study, chans + ["recomputed"], floor=False)


def test_run_fix_cross_fitted_correction_shrinks_gap():
    from mpn.fix import run_fix

    fit, second = _synthetic_prepared(1), _synthetic_prepared(2)
    out = run_fix(fit, second, second, FUNCTIONAL_GROUPS, ["textmining"], reps=20, seed=3, k=5)
    o = out["or"].set_index(["stage", "version"])["estimate"]
    assert o[("held_out_folds", "before")] < 0.8
    assert abs(np.log(o[("held_out_folds", "after")])) < abs(np.log(o[("held_out_folds", "before")]))
    assert out["report"]["gap_shrinks"]
    assert set(out["params"]["textmining"]) == {"little", "typical", "well"}
    assert out["params"]["textmining"]["typical"] == [0.0, 1.0]


def test_run_fix_without_targets_ships_nothing():
    from mpn.fix import run_fix

    fit = _synthetic_prepared(1)
    out = run_fix(fit, fit, fit, FUNCTIONAL_GROUPS, [], reps=5)
    assert out["params"] == {} and "no correction" in out["report"]["outcome"]


def test_correction_targets_depth_matched_gap():
    """Final review C1: little-studied pairs sit mostly in the shallow depth bin, and depth raises
    confirmation; the correction must remove the depth-matched gap, not the plain one."""
    rng = np.random.default_rng(11)
    n = 400_000
    group = rng.choice([0, 1, 2], size=n, p=[0.25, 0.5, 0.25]).astype(np.int8)
    p_shallow = np.where(group == 0, 0.8, np.where(group == 1, 0.4, 0.1))
    depth = np.where(rng.random(n) < p_shallow, 0, rng.integers(1, 3, n)).astype(np.int8)
    score = rng.integers(150, 1000, n).astype(np.int16)
    true = rng.random(n) < _sigmoid(_logit(score / 1000) + 0.8 * depth + 0.7 * (group == 0))
    before = fit_same_score(cells(score, true, group, depth), "group", "typical", True)["little"]
    assert before > 1.6
    params = fit_correction(score, true, group, depth)
    a, b = params["little"]
    fixed = score.astype(float) / 1000
    m = group == 0
    fixed[m] = _sigmoid(a + b * _logit(np.clip(fixed[m], 0.15, 0.999)))
    fixed = np.clip(np.floor(fixed * 1000), 150, 999).astype(np.int16)
    after = fit_same_score(cells(fixed, true, group, depth), "group", "typical", True)["little"]
    assert 0.9 <= after <= 1.1


def test_fit_correction_refuses_flat_slope():
    """Final review I8: a channel score that does not rank pairs cannot be mapped between groups."""
    rng = np.random.default_rng(5)
    n = 50_000
    group = rng.choice([0, 1, 2], size=n).astype(np.int8)
    score = rng.integers(150, 1000, n).astype(np.int16)
    true = rng.random(n) < 0.2  # unrelated to the score
    from mpn.calibration import FitFailed

    with pytest.raises(FitFailed):
        fit_correction(score, true, group)


def test_run_fix_reports_mapping_and_group_sizes():
    """Final review I8: the report shows what the correction does at fixed scores and how many pairs it rests on."""
    from mpn.fix import run_fix

    fit, second = _synthetic_prepared(1), _synthetic_prepared(2)
    rep = run_fix(fit, second, second, FUNCTIONAL_GROUPS, ["textmining"], reps=5, seed=3)["report"]
    assert rep["mapped_textmining_little"].startswith("150→")
    assert len(rep["mapped_textmining_little"].split(", ")) == 4
    assert int(rep["pairs_textmining_little"]) > 0


def test_run_fix_drops_target_that_cannot_be_fitted():
    from mpn.fix import run_fix

    fit = _synthetic_prepared(1)
    out = run_fix(fit, fit, fit, FUNCTIONAL_GROUPS, ["textmining", "fusion"], reps=5, seed=3)
    assert "fusion" in out["report"]["targets_not_fitted"]
    assert "fusion" not in out["params"] and "fusion" not in out["rejected"]
