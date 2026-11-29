import subprocess
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
ANALYSES = yaml.safe_load((ROOT / "config" / "analyses.yaml").read_text())
TABLES = ("reliability", "below150", "auroc", "or", "counts")


def test_headline_is_predeclared():
    headline = {k for k, a in ANALYSES["analyses"].items() if a.get("headline")}
    assert headline == {"reactome_human", "corum_strict_human", "gobp_yeast"}
    a = ANALYSES["analyses"]
    assert (a["reactome_human"]["score"], a["corum_strict_human"]["score"], a["gobp_yeast"]["score"]) == (
        "no_database", "recomputed", "recomputed")
    assert ANALYSES["headline_contrast"] == {"level": "little", "ref_level": "well", "depth_matched": True}


def test_database_channel_never_graded():
    assert all("database" not in chans for chans in ANALYSES["channels"].values())


def test_sample_pipeline_runs(sample_run):
    for analysis in ANALYSES["analyses"]:
        for table in TABLES:
            path = sample_run / f"{table}_{analysis}.tsv"
            assert path.exists(), path
        odds = pd.read_csv(sample_run / f"or_{analysis}.tsv", sep="\t")
        assert not odds["estimate"].isna().any(), analysis
        assert set(odds.columns) >= {"level", "estimate", "lo", "hi", "depth_matched", "skipped"}


def test_sample_headline_rows(sample_run):
    for analysis in ("reactome_human", "corum_strict_human", "gobp_yeast"):
        odds = pd.read_csv(sample_run / f"or_{analysis}.tsv", sep="\t")
        row = odds[(odds.level == "little") & odds.depth_matched]
        assert len(row) == 1
        assert row.lo.iloc[0] <= row.estimate.iloc[0] <= row.hi.iloc[0]


def test_sample_fix_runs(sample_run):
    import json

    subprocess.run(
        ["snakemake", "-s", str(ROOT / "workflow" / "Snakefile"), "--directory", str(ROOT), "-c2", "fix",
         "--config", "run=sample", f"results_dir={sample_run.parent}"],
        check=True, capture_output=True, text=True,
    )
    params = json.loads((sample_run / "fix_params.json").read_text())
    assert set(params) == {"9606", "4932"}
    assert set(params["9606"]) == {"functional", "physical"}
    for target in ("9606_functional", "9606_physical", "4932_functional"):
        report = pd.read_csv(sample_run / "fix" / f"{target}_report.tsv", sep="\t").set_index("key")["value"]
        assert "outcome" in report.index
        for groups in params[target[:4]][target[5:]].values():
            assert groups["typical"] == [0.0, 1.0]


def test_sample_release_files(sample_run):
    subprocess.run(
        ["snakemake", "-s", str(ROOT / "workflow" / "Snakefile"), "--directory", str(ROOT), "-c2", "release",
         "--config", "run=sample", f"results_dir={sample_run.parent}"],
        check=True, capture_output=True, text=True,
    )
    import json

    rel = sample_run / "release"
    params = json.loads((sample_run / "fix_params.json").read_text())
    names = {("9606", "functional"): "9606.protein.links.adjusted.v12.5.txt.gz",
             ("4932", "functional"): "4932.protein.links.adjusted.v12.5.txt.gz",
             ("9606", "physical"): "9606.protein.physical.links.adjusted.v12.5.txt.gz"}
    # Final review I4: an adjusted file ships only where a correction was accepted.
    adjusted = {name for (org, net), name in names.items() if params.get(org, {}).get(net)}
    expected = adjusted | {"9606.focused_counts.tsv", "4932.focused_counts.tsv", "fix_params.json", "LICENSE-DATA"}
    assert {p.name for p in rel.iterdir() if not p.name.startswith(".snakemake")} == expected
    counts = pd.read_csv(rel / "9606.focused_counts.tsv", sep="\t")
    assert list(counts.columns) == ["string_protein_id", "focused_count"]
    assert "STRING" in (rel / "LICENSE-DATA").read_text() and "CC BY 4.0" in (rel / "LICENSE-DATA").read_text()
