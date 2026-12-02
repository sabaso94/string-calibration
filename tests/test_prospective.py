"""The prospective check on synthetic screens (no real screen data is stored in the repo)."""

import gzip

import numpy as np
import pandas as pd
import pytest

from mpn import prospective as pr
from mpn.ids import IdTable

COLS = ["neighborhood", "neighborhood_transferred", "fusion", "cooccurence", "homology", "coexpression",
        "coexpression_transferred", "experiments", "experiments_transferred", "database", "database_transferred",
        "textmining", "textmining_transferred", "combined_score"]


def S(n: int) -> str:
    return f"9606.P{n:03d}"


def _study(proteins, groups) -> pd.DataFrame:
    return pd.DataFrame({"protein": proteins, "focused": 1, "group_focused": groups})


def test_opencell_targets_are_baits(tmp_path):
    p = tmp_path / "oc.csv"
    pd.DataFrame({"target_ensg_id": ["G1", "G1", "G2", "G2", "G9"], "interactor_ensg_id": ["G2", "G3", "G2", "G8", "G1"],
                  "pval": 1}).to_csv(p, index=False)
    table = {"G1": S(1), "G2": S(2), "G3": S(3)}
    sc = pr.load_opencell(p, table)
    assert sc.baits == {S(1), S(2)}  # G9 does not map
    assert sc.universe == {S(1), S(2), S(3)}
    assert sc.true == {(S(1), S(2)), (S(1), S(3))}  # the self-pair and unmapped partners are dropped


def _bioplex(tmp_path):
    def w(name, df):
        df.to_csv(tmp_path / name, sep="\t", index=False)
        return tmp_path / name

    files = dict(
        baits_new_list=w("b3.tsv", pd.DataFrame({"Symbol": "x", "GeneID": ["1", "2", "3"]})),
        baits_old_list=w("b2.tsv", pd.DataFrame({"Symbol": "x", "GeneID": ["1"]})),
        network=w("net.tsv", pd.DataFrame({"GeneA": ["1", "2", "3"], "GeneB": ["4", "5", "6"]})),
        # 1 is an old bait; 4 -> 2 has the new bait as prey only; 2 -> 5 and 3 -> 6 count; 3 -> 4 was known before.
        directed=w("dir.tsv", pd.DataFrame({"Bait GeneID": ["1", "4", "2", "3", "3"],
                                            "Prey GeneID": ["4", "2", "5", "6", "4"]})),
        old_pairs=w("old.tsv", pd.DataFrame({"GeneA": ["4"], "GeneB": ["3"]})),
    )
    return files


def test_bioplex_keeps_only_new_baits(tmp_path):
    table = {str(n): S(n) for n in range(1, 7)}
    sc = pr.load_bioplex_new_baits(table=table, **_bioplex(tmp_path))
    assert sc.baits == {S(2), S(3)}
    assert sc.universe == {S(n) for n in range(1, 7)}
    assert sc.true == {(S(2), S(5)), (S(3), S(6))}
    assert sc.removed == {(S(3), S(4))}


def test_screen_pairs_are_bait_pairs_only():
    screen = pr.Screen("s", baits=frozenset({S(1)}), universe=frozenset(S(n) for n in range(1, 5)),
                       true=frozenset({(S(1), S(2))}), removed=frozenset({(S(1), S(4))}))
    scores = pd.DataFrame({"protein1": [S(1), S(1), S(1), S(2), S(1)], "protein2": [S(2), S(3), S(4), S(3), S(9)],
                           "all": [700, 100, 900, 800, 800]})
    study = _study([S(1), S(2), S(3)], ["well", "little", "typical"])
    sp = pr.screen_pairs(screen, scores, ["all"], study, abundance=np.array([2, 1, 0, 2], dtype=np.int8))
    assert list(zip(sp.proteins[sp.i], sp.proteins[sp.j])) == [(S(1), S(2)), (S(1), S(3))]
    assert sp.true.tolist() == [True, False]
    assert sp.score["all"].tolist() == [700, 0]  # 100 is below the listing floor
    assert sp.group.tolist() == [0, 1]  # the less-studied protein's group
    assert sp.abundance.tolist() == [1, 0]  # the less abundant protein's bin
    assert sp.counts["tested_pairs"] == 2 and sp.counts["pairs_set_aside"] == 1
    assert sp.counts["listed_pairs_all"] == 1


def test_abundance_codes(tmp_path):
    p = tmp_path / "pax.txt"
    p.write_text("#name: x\n#id\tabundance\traw\n" + "".join(f"{S(n)}\t{a}\t1\n" for n, a in [(1, 1), (2, 5), (3, 9), (4, 0)]))
    codes = pr.abundance_codes(p, np.array([S(1), S(2), S(3), S(4), S(5)], dtype=object))
    assert codes.tolist() == [1, 1, 2, 0, 0]


@pytest.mark.parametrize("lo, hi, expected", [
    (1.2, 2.0, "gap above 1"), (0.4, 0.9, "gap below 1"), (0.8, 1.3, "no gap"), (0.3, 2.0, "inconclusive"),
    (float("nan"), 2.0, "not estimable"),
])
def test_verdict_follows_the_declared_rule(lo, hi, expected):
    assert pr.verdict(lo, hi) == expected


def _planted(odds_ratio: float, seed: int = 7):
    """A synthetic screen in which little-studied pairs are true with ``odds_ratio`` times the odds."""
    rng = np.random.default_rng(seed)
    proteins = np.array([S(n) for n in range(400)], dtype=object)
    groups = rng.choice(["little", "typical", "well"], size=400, p=[0.25, 0.5, 0.25])
    baits = proteins[:60]
    i, j = np.triu_indices(400, 1)
    keep = i < 60
    i, j = i[keep], j[keep]
    score = rng.integers(150, 1000, size=len(i))
    code = pd.Series({"little": 0, "typical": 1, "well": 2})[groups].to_numpy()
    little = np.minimum(code[i], code[j]) == 0
    logit = -1.5 + np.log(score / 1000 / (1 - score / 1000)) + np.log(odds_ratio) * little
    true = rng.random(len(i)) < 1 / (1 + np.exp(-logit))
    screen = pr.Screen("planted", frozenset(baits), frozenset(proteins),
                       frozenset(zip(proteins[i[true]], proteins[j[true]])))
    scores = pd.DataFrame({"protein1": proteins[i], "protein2": proteins[j], "all": score})
    return screen, scores, _study(proteins, groups)


def test_planted_gap_is_recovered_and_null_gives_none():
    for planted, lo, hi in ((3.0, 2.4, 3.7), (1.0, 0.8, 1.25)):
        screen, scores, study = _planted(planted)
        sp = pr.screen_pairs(screen, scores, ["all"], study)
        odds = pr.screen_tables(sp, "all", reps=30, seed=1)["or"]
        row = odds[(odds.level == "little") & ~odds.matched].iloc[0]
        assert lo < row.estimate < hi, (planted, row.estimate)
        assert row.verdict == ("gap above 1" if planted > 1 else "no gap")


def test_shuffled_study_groups_give_no_gap():
    screen, scores, study = _planted(3.0)
    study = study.assign(group_focused=np.random.default_rng(3).permutation(study.group_focused.to_numpy()))
    sp = pr.screen_pairs(screen, scores, ["all"], study)
    odds = pr.screen_tables(sp, "all", reps=30, seed=1)["or"]
    row = odds[(odds.level == "little") & ~odds.matched].iloc[0]
    assert 0.8 < row.estimate < 1.25


def test_run_end_to_end_on_synthetic_files(tmp_path):
    rng = np.random.default_rng(11)
    n = 120
    prot = [S(k) for k in range(n)]
    al = pd.concat([
        pd.DataFrame({"#string_protein_id": prot, "alias": [f"ENSG{k:011d}" for k in range(n)], "source": "Ensembl_gene"}),
        pd.DataFrame({"#string_protein_id": prot, "alias": [str(1000 + k) for k in range(n)],
                      "source": "Ensembl_HGNC_Entrez_Gene_ID"}),
        pd.DataFrame({"#string_protein_id": prot, "alias": [f"U{k:03d}" for k in range(n)], "source": "Ensembl_UniProt_AC"}),
    ])
    al.to_csv(tmp_path / "aliases.txt.gz", sep="\t", index=False)
    i, j = np.triu_indices(n, 1)
    links = pd.DataFrame(0, index=range(len(i)), columns=COLS)
    links.insert(0, "protein2", [prot[k] for k in j])
    links.insert(0, "protein1", [prot[k] for k in i])
    links["textmining"] = rng.integers(150, 950, len(i))
    links["coexpression"] = rng.integers(150, 950, len(i))
    links["combined_score"] = 500
    both = pd.concat([links, links.rename(columns={"protein1": "protein2", "protein2": "protein1"})[links.columns]])
    with gzip.open(tmp_path / "links.txt.gz", "wt") as fh:
        both.to_csv(fh, sep=" ", index=False)
    papers = [(9606, 1000 + k, pm) for k in range(n) for pm in range(1, 1 + ((k * 7) % 40) * 3)]
    papers += [(9606, 1000 + k, 99_000_000 + k) for k in range(n)]  # after the cut: ignored
    pd.DataFrame(papers, columns=["#tax_id", "GeneID", "PubMed_ID"]).to_csv(tmp_path / "g2p.gz", sep="\t", index=False)
    (tmp_path / "reactome.txt").write_text("".join(
        f"U{k:03d}\tR-HSA-{k // 10}\turl\tname\tTAS\tHomo sapiens\n" for k in range(n)))
    pick = rng.random(len(i)) < 0.3
    bait = i < 30
    pd.DataFrame({"target_ensg_id": [f"ENSG{k:011d}" for k in i[pick & bait]],
                  "interactor_ensg_id": [f"ENSG{k:011d}" for k in j[pick & bait]]}).to_csv(tmp_path / "oc.csv", index=False)
    ids = [str(1000 + k) for k in range(n)]
    tsv = dict(sep="\t", index=False)
    pd.DataFrame({"GeneID": ids[:60]}).to_csv(tmp_path / "b3.tsv", **tsv)
    pd.DataFrame({"GeneID": ids[:20]}).to_csv(tmp_path / "b2.tsv", **tsv)
    pd.DataFrame({"GeneA": ids[:60], "GeneB": ids[60:]}).to_csv(tmp_path / "net.tsv", **tsv)
    newb = (i >= 20) & (i < 60) & pick
    pd.DataFrame({"Bait GeneID": [ids[k] for k in i[newb]], "Prey GeneID": [ids[k] for k in j[newb]]}).to_csv(
        tmp_path / "dir.tsv", **tsv)
    pd.DataFrame({"GeneA": ids[20:22], "GeneB": ids[70:72]}).to_csv(tmp_path / "old.tsv", **tsv)
    (tmp_path / "pax.txt").write_text("#x\n" + "".join(f"{prot[k]}\t{k + 1}\t1\n" for k in range(0, n, 2)))
    files = {"aliases": "aliases.txt.gz", "links": "links.txt.gz", "gene2pubmed": "g2p.gz", "reactome": "reactome.txt",
             "opencell": "oc.csv", "bioplex_directed": "dir.tsv", "bioplex_baits_new": "b3.tsv",
             "bioplex_baits_old": "b2.tsv", "bioplex_network": "net.tsv", "bioplex_old_pairs": "old.tsv",
             "paxdb": "pax.txt"}
    t = pr.run(tmp_path, files, taxid=9606, max_genes=100, pmid_max=32_600_000, set_size={"lo": 3, "hi": 100},
               reps=5, seed=1)
    odds = t["or"]
    assert list(odds.columns) == pr.OR_COLUMNS
    assert set(odds.reference) == {"reactome", "opencell", "bioplex3_new_baits"}
    assert set(odds.score) == {"all", "literature", "literature_free"}
    assert set(odds.matched_on) == {"nothing", "annotation depth", "abundance"}
    c = t["counts"].set_index(["reference", "key"])["value"]
    assert c["bioplex3_new_baits", "baits"] == 40 and c["opencell", "baits"] == 30
    assert c["all", "pmid_max"] == 32_600_000
    assert float(c["all", "share_within_1"]) < 1  # the made-up combined score is not the rule's
    assert set(t["reliability"].columns) >= {"reference", "score", "group", "bin", "observed", "n"}


def test_report_renders_from_tables():
    from mpn.figures import fig5_prospective, prospective_md

    rows = []
    for ref, on in (("reactome", "annotation depth"), ("opencell", "abundance")):
        for score in pr.SCORES:
            for level in ("little", "typical"):
                for matched in (False, True):
                    rows.append({"reference": ref, "score": score, "level": level, "estimate": 1.5, "lo": 1.2, "hi": 1.9,
                                 "matched": matched, "matched_on": on if matched else "nothing", "skipped": 0,
                                 "reps": 5, "verdict": pr.verdict(1.2, 1.9)})
    tables = {"or": pd.DataFrame(rows), "counts": pd.DataFrame({"reference": ["opencell"], "key": ["baits"], "value": [3]}),
              "reliability": pd.DataFrame({"reference": ["opencell"], "score": ["all"], "group": ["little"],
                                           "bin": ["150-199"], "mean_score": [0.17], "observed": [0.1], "n": [200.0],
                                           "drawn": [True]})}
    assert len(fig5_prospective(tables).axes) == 2
    md = prospective_md(tables)
    assert "| OpenCell screen | Literature | 1.50 (1.20–1.90) | abundance | gap above 1 |" in md
    assert "prospective-design.md" in md
