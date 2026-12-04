"""The learned combination on synthetic pairs."""

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

from mpn import learned as ln
from mpn.calibration import cells, fit_same_score
from mpn.ids import MappingReport
from mpn.references import Reference
from mpn.scores import PRIOR

K = 3
SEED = 7


def _sigmoid(x):
    return 1 / (1 + np.exp(-x))


def _string_rule(channels: np.ndarray) -> np.ndarray:
    """STRING's combination of channel scores that each carry the prior."""
    s = (np.maximum(channels / 1000, PRIOR) - PRIOR) / (1 - PRIOR)
    combined = (1 - np.prod(1 - s, axis=1)) * (1 - PRIOR) + PRIOR
    return np.floor(combined * 1000 + 1e-9).astype(np.int16)


def simulate(n_pairs=40_000, n_proteins=600, little_log_or=0.0, shuffle=False, seed=1):
    """Pairs with two channels: ``a`` carries the signal, ``b`` is noise that STRING's rule still counts."""
    rng = np.random.default_rng(seed)
    prot_group = rng.choice([0, 1, 2], size=n_proteins, p=[0.25, 0.5, 0.25]).astype(np.int8)
    i, j = rng.integers(0, n_proteins, n_pairs), rng.integers(0, n_proteins, n_pairs)
    keep = i != j
    i, j = np.minimum(i, j)[keep], np.maximum(i, j)[keep]
    x = rng.integers(150, 900, (len(i), 2)).astype(np.float32)
    group = np.minimum(prot_group[i], prot_group[j])
    true = rng.random(len(i)) < _sigmoid(-3 + 6 * x[:, 0] / 1000 + little_log_or * (group == 0))
    if shuffle:
        true = rng.permutation(true)
    depth = np.zeros(len(i), dtype=np.int8)
    return dict(x=x, string=_string_rule(x), true=true, i=i, j=j, group=group, depth=depth, n_proteins=n_proteins)


def held_out(s):
    folds = ln.protein_folds(s["n_proteins"], K, SEED)
    return ln.out_of_fold(s["x"], s["string"], s["true"], s["i"], s["j"], folds, K, SEED).scores


def measures(s, score):
    return ln.ranking_and_calibration(cells(score, s["true"], s["group"], s["depth"]))


def test_folds_are_equal_shares_and_repeatable():
    folds = ln.protein_folds(100, 5, SEED)
    assert np.bincount(folds).tolist() == [20] * 5
    assert np.array_equal(folds, ln.protein_folds(100, 5, SEED))
    assert not np.array_equal(folds, ln.protein_folds(100, 5, SEED + 1))


def test_every_pair_is_tested_once_by_a_model_that_saw_neither_protein():
    s = simulate(n_pairs=5_000, n_proteins=200)
    folds = ln.protein_folds(s["n_proteins"], 5, SEED)
    tested = np.zeros(len(s["i"]), dtype=int)
    n_splits = 0
    for train, test in ln.splits(folds[s["i"]], folds[s["j"]], 5):
        n_splits += 1
        tested += test
        seen = set(s["i"][train]) | set(s["j"][train])
        assert not seen & (set(s["i"][test]) | set(s["j"][test]))
        assert train.any()
    assert n_splits == 15
    assert (tested == 1).all()


def test_to_score_truncates_and_stays_in_range():
    assert ln.to_score(np.array([0.0, 0.0004, 0.1509, 0.9, 0.9999, 1.0])).tolist() == [1, 1, 150, 900, 999, 999]


def test_measures_match_scikit_learn():
    rng = np.random.default_rng(3)
    score = rng.integers(1, 1000, 20_000).astype(np.int16)
    true = rng.random(20_000) < score / 1000
    zeros = np.zeros(20_000, dtype=np.int8)
    m = ln.ranking_and_calibration(cells(score, true, zeros, zeros))
    assert m["average_precision"] == pytest.approx(average_precision_score(true, score))
    assert m["auroc"] == pytest.approx(roc_auc_score(true, score))
    assert m["brier"] == pytest.approx(brier_score_loss(true, score / 1000))


def test_learned_score_beats_the_fixed_rule_when_a_channel_is_noise():
    s = simulate()
    scores = held_out(s)
    string, recal, learned = (measures(s, scores[name]) for name in ln.SCORES)
    assert learned["average_precision"] > string["average_precision"] + 0.02
    assert learned["brier"] < recal["brier"] < string["brier"]
    # Recalibration is monotone, so it cannot change the ranking by more than rounding.
    assert recal["auroc"] == pytest.approx(string["auroc"], abs=0.005)


def test_shuffled_labels_give_no_skill():
    s = simulate(shuffle=True)
    learned = measures(s, held_out(s)["learned"])
    assert learned["auroc"] == pytest.approx(0.5, abs=0.02)
    assert learned["average_precision"] == pytest.approx(s["true"].mean(), abs=0.02)


def test_a_planted_study_gap_survives_learning():
    """The model sees no study information, so it cannot remove a gap that is not in the channels."""
    s = simulate(little_log_or=np.log(3))
    c = cells(held_out(s)["learned"], s["true"], s["group"], s["depth"])
    assert fit_same_score(c, "group", "well", False, clip=ln.CLIP)["little"] == pytest.approx(3, rel=0.25)
    s0 = simulate()
    c0 = cells(held_out(s0)["learned"], s0["true"], s0["group"], s0["depth"])
    assert fit_same_score(c0, "group", "well", False, clip=ln.CLIP)["little"] == pytest.approx(1, rel=0.2)


def test_run_end_to_end_on_a_synthetic_reference():
    rng = np.random.default_rng(5)
    proteins = [f"9606.P{n:03d}" for n in range(300)]
    sets = {f"set{n}": frozenset(rng.choice(proteins, 12, replace=False)) for n in range(120)}
    ref = Reference("toy", 9606, "functional", "independent", sets, {}, MappingReport(0, 0, 0))
    together = {frozenset(p) for members in sets.values() for p in
                [(a, b) for a in members for b in members if a < b]}
    rows = []
    for a in range(300):
        for b in rng.choice(np.arange(a + 1, 300), min(60, 299 - a), replace=False) if a < 299 else []:
            hit = frozenset((proteins[a], proteins[b])) in together
            rows.append((proteins[a], proteins[b], int(rng.integers(300, 900) if hit else rng.integers(41, 700)),
                         int(rng.integers(41, 900))))
    sc = pd.DataFrame(rows, columns=["protein1", "protein2", "ch_experiments", "ch_textmining"])
    sc["no_database"] = _string_rule(sc[["ch_experiments", "ch_textmining"]].to_numpy(dtype=float))
    study = pd.DataFrame({"protein": proteins, "focused": rng.integers(0, 200, 300),
                          "group_focused": rng.choice(["little", "typical", "well"], 300)})

    # A second reference on half of the proteins, never trained on.
    other = Reference("other", 9606, "functional", "independent",
                      {f"o{n}": frozenset(rng.choice(proteins[:150], 10, replace=False)) for n in range(40)}, {},
                      MappingReport(0, 0, 0))

    t = ln.run(ref, sc, study, ["experiments", "textmining"], k=K, reps=5, seed=SEED, transfer=[other])

    assert list(t["metrics"].columns) == ln.METRIC_COLUMNS
    assert set(t["metrics"]["reference"]) == {"toy", "other"}
    assert set(t["metrics"]["score"]) == {*ln.SCORES, *[f"{a} - {b}" for a, b in ln.DIFFERENCES]}
    assert set(t["metrics"]["measure"]) == set(ln.MEASURES)
    assert np.isfinite(t["metrics"]["estimate"]).all()
    assert len(t["or"]) == 2 * len(ln.SCORES) * 2 * 2  # per reference: little and typical, plain and depth-matched
    assert set(t["reliability"]["score"]) == set(ln.SCORES)
    assert list(t["importance"].columns) == ln.IMPORTANCE_COLUMNS
    assert set(t["importance"]["channel"]) == {"experiments", "textmining", "literature_share"}
    assert set(t["importance"]["score"]) == {"string", "learned", "learned - string"}
    counts = t["counts"][t["counts"].reference == "toy"].set_index("key")["value"]
    assert int(t["counts"][t["counts"].reference == "other"].set_index("key")["value"]["proteins_in_training_reference"]) > 0
    assert int(counts["models"]) == K * (K + 1) // 2
    in_ref = set().union(*sets.values())
    listed = (sc["no_database"] >= 150) & sc["protein1"].isin(in_ref) & sc["protein2"].isin(in_ref)
    assert int(counts["listed_pairs"]) == int(listed.sum())



def test_average_precision_matches_scikit_learn_with_weights():
    rng = np.random.default_rng(4)
    score = rng.integers(1, 1000, 5_000).astype(np.int16)
    true = rng.random(5_000) < score / 1000
    w = rng.poisson(1.0, 5_000).astype(float)
    assert ln.average_precision(score, true) == pytest.approx(average_precision_score(true, score))
    assert ln.average_precision(score, true, w) == pytest.approx(average_precision_score(true, score, sample_weight=w))


def test_combine_channels_is_the_string_rule():
    x = np.array([[41, 41], [500, 41], [500, 500], [999, 999]], dtype=np.float32)
    assert ln.combine_channels(x).tolist() == [41, 500, _string_rule(x)[2], 999]
    assert np.array_equal(ln.combine_channels(x)[:3], _string_rule(x)[:3])


def test_transfer_folds_never_reuse_a_seen_protein():
    train_proteins = np.array(["a", "b", "c", "d"], dtype=object)
    folds = np.array([0, 1, 2, 1], dtype=np.int8)
    empty = np.zeros(0)
    other = ln.PairSet("o", np.array(["a", "c", "x", "y"], dtype=object), np.array([0, 0, 2]), np.array([1, 2, 3]),
                       empty, empty, empty, empty, empty)
    fi, fj = ln.transfer_folds(train_proteins, folds, other)
    # a-c keeps both folds; a-x takes a's fold twice; x-y (both unseen) goes to fold 0.
    assert list(zip(fi.tolist(), fj.tolist())) == [(0, 2), (0, 0), (0, 0)]


def test_transfer_pairs_are_scored_without_training_on_them():
    s, t = simulate(seed=1), simulate(n_pairs=8_000, seed=2)
    folds = ln.protein_folds(s["n_proteins"], K, SEED)
    fi, fj = folds[t["i"]], folds[t["j"]]
    alone = ln.out_of_fold(s["x"], s["string"], s["true"], s["i"], s["j"], folds, K, SEED)
    both = ln.out_of_fold(s["x"], s["string"], s["true"], s["i"], s["j"], folds, K, SEED,
                          transfer={"t": (t["x"], t["string"], fi, fj)})
    assert np.array_equal(alone.scores["learned"], both.scores["learned"])  # the transfer set changes no model
    scores = both.transfer["t"]
    assert (scores["learned"] > 0).all() and (scores["recalibrated"] > 0).all()
    assert measures(t, scores["learned"])["average_precision"] > measures(t, scores["string"])["average_precision"] + 0.02


def test_shuffling_finds_the_channel_that_carries_the_signal():
    s = simulate()
    folds = ln.protein_folds(s["n_proteins"], K, SEED)
    held = ln.out_of_fold(s["x"], s["string"], s["true"], s["i"], s["j"], folds, K, SEED, shuffle=True)
    p = ln.PairSet("s", np.arange(s["n_proteins"]), s["i"], s["j"], s["x"], s["string"], s["true"], s["group"], s["depth"])
    base = {"string": ln.combine_channels(s["x"]), "learned": held.scores["learned"]}
    imp = ln._importance_statistic(base, held.shuffled, ["experiments", "coexpression"], p)(None)
    assert imp["learned|experiments"] > 0.1
    assert imp["learned|coexpression"] == pytest.approx(0, abs=0.01)  # the model ignores the noise channel
    assert imp["string|experiments"] > 0.05
    assert imp["learned|literature_share"] == pytest.approx(1, abs=0.05)


def test_report_renders_from_tables():
    from mpn.figures import fig6_learned, learned_md

    names = [*ln.SCORES, *[f"{a} - {b}" for a, b in ln.DIFFERENCES]]
    refs = ("reactome", "kegg_human")
    channels = ("experiments", "textmining")
    tables = {
        "metrics": pd.DataFrame([{"reference": r, "score": s, "measure": m, "estimate": 0.5, "lo": 0.4, "hi": 0.6}
                                 for r in refs for s in names for m in ln.MEASURES]),
        "or": pd.DataFrame([{"reference": r, "score": s, "level": lv, "estimate": 2.0, "lo": 1.5, "hi": 2.5,
                             "depth_matched": dm, "skipped": 0, "reps": 5}
                            for r in refs for s in ln.SCORES for lv in ("little", "typical") for dm in (False, True)]),
        "reliability": pd.DataFrame([{"reference": r, "score": s, "bin": "200-299", "mean_score": 0.25, "observed": 0.2,
                                      "n": 500.0, "drawn": True} for r in refs for s in ln.SCORES]),
        "importance": pd.DataFrame([{"score": s, "channel": c, "estimate": 0.1, "lo": 0.05, "hi": 0.15}
                                    for s in ("string", "learned", "learned - string")
                                    for c in ((*channels, "literature_share") if " - " not in s else ("literature_share",))]),
        "counts": pd.DataFrame({"reference": ["reactome"], "key": ["models"], "value": ["15"]}),
        "channel_gaps": pd.DataFrame([{"level": "little", "estimate": 3.0, "lo": 2.0, "hi": 4.0, "depth_matched": True,
                                       "channel": "textmining"}]),
    }
    assert len(fig6_learned(tables).axes) == 3
    md = learned_md(tables)
    assert "| Learned combination | 0.500 (0.400 to 0.600) | 0.500 (0.400 to 0.600) | 0.500 (0.400 to 0.600) |" in md
    assert "| Learned combination minus STRING formula, recalibrated |" in md
    assert "### KEGG (transfer)" in md
    assert "| Text mining | 0.100 (0.050 to 0.150) | 0.100 (0.050 to 0.150) | 3.00 (2.00 to 4.00) |" in md
    assert "| Experiments | 0.100 (0.050 to 0.150) | 0.100 (0.050 to 0.150) | not estimated |" in md
    assert "| Learned combination minus STRING formula | 0.100 (0.050 to 0.150) |" in md
    assert "| Reactome (training reference) | Learned combination | little | annotation depth | 2.00 (1.50–2.50) |" in md
    assert "learned-design.md" in md
