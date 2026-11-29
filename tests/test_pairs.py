import numpy as np
import pandas as pd

from mpn.ids import MappingReport
from mpn.pairs import build_pairs
from mpn.references import Reference


def _ref(sets, excluded_pairs=frozenset()):
    return Reference("toy", 9606, "functional", "held-out",
                     {k: frozenset(v) for k, v in sets.items()}, {}, MappingReport(0, 0, 0),
                     frozenset(frozenset(p) for p in excluded_pairs))


def _scores(rows):
    return pd.DataFrame(rows, columns=["protein1", "protein2", "recomputed", "no_database"])


SETS = {"s1": {"A", "B", "C"}, "s2": {"C", "D"}}


def _pairs_as_names(p):
    return [(p.proteins[a], p.proteins[b]) for a, b in zip(p.i, p.j)]


def test_all_pairs_of_reference_proteins():
    p = build_pairs(_ref(SETS), _scores([]), ["recomputed"])
    assert len(p.i) == 6
    assert (p.i < p.j).all()


def test_true_iff_shared_set():
    p = build_pairs(_ref(SETS), _scores([]), ["recomputed"])
    truth = dict(zip(_pairs_as_names(p), p.true))
    assert truth == {("A", "B"): True, ("A", "C"): True, ("B", "C"): True, ("C", "D"): True,
                     ("A", "D"): False, ("B", "D"): False}


def test_unlisted_and_dropped_below_150_are_zero():
    scores = _scores([("A", "B", 300, 41), ("A", "D", 149, 149), ("C", "D", 700, 650)])
    p = build_pairs(_ref(SETS), scores, ["recomputed", "no_database"])
    got = {pair: (p.score["recomputed"][k], p.score["no_database"][k]) for k, pair in enumerate(_pairs_as_names(p))}
    assert got[("A", "B")] == (300, 0)
    assert got[("A", "D")] == (0, 0)
    assert got[("C", "D")] == (700, 650)
    assert got[("B", "C")] == (0, 0)  # unlisted
    assert p.score["recomputed"].dtype == np.int16


def test_universe_fixed_across_scores():
    scores = _scores([("A", "B", 300, 41)])
    p = build_pairs(_ref(SETS), scores, ["recomputed", "no_database"])
    assert all(len(v) == len(p.i) for v in p.score.values())
    assert len(p.true) == len(p.i)


def test_strict_pairs_removed_not_relabelled():
    p = build_pairs(_ref(SETS, excluded_pairs=[("A", "B")]), _scores([]), ["recomputed"])
    names = _pairs_as_names(p)
    assert ("A", "B") not in names
    assert len(names) == 5
    assert dict(zip(names, p.true))[("A", "C")]


def test_no_self_pairs():
    p = build_pairs(_ref({"s": {"A", "B", "C"}}), _scores([("A", "A", 900, 900)]), ["recomputed"])
    assert (p.i != p.j).all()


def test_depth_counts_sets_per_protein():
    p = build_pairs(_ref(SETS), _scores([]), ["recomputed"])
    depth = dict(zip(p.proteins, p.depth))
    assert depth == {"A": 1, "B": 1, "C": 2, "D": 1}


def test_floor_can_be_kept_off_for_recombination():
    scores = _scores([("A", "B", 120, 41)])
    p = build_pairs(_ref(SETS), scores, ["recomputed"], floor=False)
    k = _pairs_as_names(p).index(("A", "B"))
    assert p.score["recomputed"][k] == 120
