import numpy as np
import pandas as pd
import pytest

from mpn.calibration import (
    BootstrapResult,
    FitFailed,
    auroc,
    below150,
    bootstrap,
    cells,
    fit_same_score,
    pair_weights,
    poisson_weights,
    reliability,
)


def _sigmoid(x):
    return 1 / (1 + np.exp(-x))


def _logit(p):
    return np.log(p / (1 - p))


def simulate(n_pairs=200_000, n_proteins=4_000, little_log_or=0.0, seed=1):
    """Random pairs of proteins with a calibrated score, plus a study-group effect."""
    rng = np.random.default_rng(seed)
    prot_group = rng.choice([0, 1, 2], size=n_proteins, p=[0.25, 0.5, 0.25]).astype(np.int8)
    i = rng.integers(0, n_proteins, n_pairs)
    j = rng.integers(0, n_proteins, n_pairs)
    keep = i != j
    i, j = np.minimum(i, j)[keep], np.maximum(i, j)[keep]
    group = np.minimum(prot_group[i], prot_group[j])
    score = rng.integers(150, 1000, len(i)).astype(np.int16)
    p = _sigmoid(_logit(score / 1000) + little_log_or * (group == 0))
    true = rng.random(len(i)) < p
    depth = rng.integers(0, 3, len(i)).astype(np.int8)
    return dict(i=i, j=j, n_proteins=n_proteins, group=group, depth=depth, score=score, true=true)


def test_cells_sum_to_pairs():
    s = simulate(n_pairs=5_000)
    s["score"][:100] = 0  # below 150
    c = cells(s["score"], s["true"], s["group"], s["depth"])
    assert c["n"].sum() == (s["score"] > 0).sum()
    assert c["k"].sum() == (s["true"] & (s["score"] > 0)).sum()
    assert set(c.columns) >= {"score", "group", "depth", "n", "k"}
    assert set(c["group"]) <= {"little", "typical", "well", "none"}
    assert set(c["depth"]) <= {"1", "2-3", "4+"}


def test_cells_keeps_proteins_without_group():
    score = np.array([300, 300], dtype=np.int16)
    c = cells(score, np.array([True, False]), np.array([-1, 0], dtype=np.int8), np.array([0, 0], dtype=np.int8))
    assert c.set_index("group").loc["none", "n"] == 1


def test_reliability_bins_and_drawn_flag():
    score = np.array([150] * 60 + [199] * 60 + [200] * 50 + [999] * 120, dtype=np.int16)
    true = np.zeros(len(score), dtype=bool)
    true[:30] = True  # 30 of the 120 pairs in the 150-199 bin
    group = np.ones(len(score), dtype=np.int8)
    depth = np.zeros(len(score), dtype=np.int8)
    r = reliability(cells(score, true, group, depth), by=[])
    r = r.set_index("bin")
    assert list(r.index) == ["150-199", "200-299", "900-999"]
    assert r.loc["150-199", "n"] == 120 and r.loc["150-199", "observed"] == pytest.approx(0.25)
    assert r.loc["150-199", "mean_score"] == pytest.approx((150 * 60 + 199 * 60) / 120 / 1000)
    assert r.loc["150-199", "drawn"] and not r.loc["200-299", "drawn"] and r.loc["900-999", "drawn"]


def test_below150_rates_per_group():
    score = np.array([0, 0, 0, 0, 500], dtype=np.int16)
    true = np.array([True, False, False, True, True])
    group = np.array([0, 0, 2, 2, 0], dtype=np.int8)
    b = below150(score, true, group).set_index("group")
    assert b.loc["little", "n"] == 2 and b.loc["little", "observed"] == pytest.approx(0.5)
    assert b.loc["all", "n"] == 4


def test_same_score_or_recovers_known_effect():
    s = simulate(little_log_or=np.log(0.5))
    c = cells(s["score"], s["true"], s["group"], s["depth"])
    est = fit_same_score(c, "group", ref_level="well", depth_matched=False)
    assert 0.45 <= est["little"] <= 0.55
    assert 0.9 <= est["typical"] <= 1.1
    assert 0.45 <= fit_same_score(c, "group", ref_level="well", depth_matched=True)["little"] <= 0.55


def _or_statistic(s, depth_matched=False):
    def stat(w):
        pw = None if w is None else pair_weights(w, s["i"], s["j"])
        c = cells(s["score"], s["true"], s["group"], s["depth"], pw)
        return fit_same_score(c, "group", ref_level="well", depth_matched=depth_matched)
    return stat


def test_or_is_one_without_effect():
    s = simulate(n_pairs=60_000, n_proteins=3_000, seed=3)
    res = bootstrap(s["n_proteins"], _or_statistic(s), reps=200, seed=20261201)
    assert isinstance(res, BootstrapResult)
    assert res.lo["little"] < 1 < res.hi["little"]
    assert res.reps == 200 and res.skipped == 0


def test_pair_weight_is_product():
    w = np.array([0, 1, 2, 3], dtype=np.float32)
    assert pair_weights(w, np.array([0, 1, 2]), np.array([1, 2, 3])).tolist() == [0, 2, 6]


def test_poisson_weights_mean_one():
    w = poisson_weights(100_000, np.random.default_rng(0))
    assert w.dtype == np.float32 and abs(w.mean() - 1) < 0.01


def test_auroc_perfect_and_random():
    score = np.array([200, 200, 900, 900], dtype=np.int16)
    true = np.array([False, False, True, True])
    group = np.zeros(4, dtype=np.int8)
    depth = np.zeros(4, dtype=np.int8)
    assert auroc(cells(score, true, group, depth), "little") == pytest.approx(1.0)
    flat = np.full(4, 500, dtype=np.int16)
    assert auroc(cells(flat, true, group, depth), "little") == pytest.approx(0.5)
    assert auroc(cells(score, true, group, depth), "all") == pytest.approx(1.0)


def test_fit_fails_on_empty_level():
    s = simulate(n_pairs=5_000)
    c = cells(s["score"], s["true"], s["group"], s["depth"])
    c.loc[c.group == "little", ["n", "k"]] = 0
    with pytest.raises(FitFailed):
        fit_same_score(c, "group", ref_level="well", depth_matched=False)


def test_bootstrap_skips_empty_group():
    # Only two proteins are little-studied, so some replicates give them weight 0.
    s = simulate(n_pairs=20_000, n_proteins=400, seed=5)
    prot_group = np.ones(400, dtype=np.int8)
    prot_group[:200] = 2
    prot_group[[0, 1]] = 0
    s["group"] = np.minimum(prot_group[s["i"]], prot_group[s["j"]])
    reps = 40
    res = bootstrap(s["n_proteins"], _or_statistic(s), reps=reps, seed=7)

    rng = np.random.default_rng(7)
    expected_skips = sum(poisson_weights(400, rng)[[0, 1]].sum() == 0 for _ in range(reps))
    assert expected_skips > 0
    assert res.skipped == expected_skips
    assert np.isfinite(res.lo["little"]) and res.lo["little"] > 0
    assert np.isfinite(res.hi["little"])


def test_cells_custom_labels():
    from mpn.calibration import GRID_LABELS, grid_codes

    codes = np.array([0, 1, 2, -1], dtype=np.int8)
    g = grid_codes(codes, np.array([0, 0, 1, 3]), np.array([2, 1, 2, 0]))
    assert [GRID_LABELS[c + 1] for c in g] == ["little-well", "little-typical", "typical-well", "none"]
    score = np.array([300, 300, 300, 300], dtype=np.int16)
    c = cells(score, np.ones(4, dtype=bool), g, np.zeros(4, dtype=np.int8), labels=GRID_LABELS)
    assert sorted(c.group) == ["little-typical", "little-well", "none", "typical-well"]
