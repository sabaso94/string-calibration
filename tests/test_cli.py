import gzip
import json

import numpy as np
import pandas as pd
import pytest

from mpn.cli import main
from mpn.scores import FUNCTIONAL_GROUPS, recombine


def _pubcounts(path, links: pd.DataFrame, missing: set[str] = frozenset()):
    prots = sorted(set(links.protein1) | set(links.protein2))
    df = pd.DataFrame({"string_protein_id": prots, "focused_count": np.arange(len(prots))})
    df = df[~df.string_protein_id.isin(missing)]
    df.to_csv(path, sep="\t", index=False)
    return path


def _sample(data_dir, taxid=9606):
    return pd.read_csv(data_dir / f"{taxid}.protein.links.full.v12.5.txt.gz", sep=" ")


def _params(path, params):
    path.write_text(json.dumps(params))
    return path


def _run(tmp_path, links_path, pub, params, capsys):
    out = tmp_path / "out.tsv"
    code = main(["--links", str(links_path), "--pubcounts", str(pub), "--params", str(params), "--out", str(out)])
    return code, out, capsys.readouterr().err


def test_refuses_other_organism(tmp_path, data_dir, capsys):
    links = _sample(data_dir).head(20)
    links["protein1"] = links.protein1.str.replace("9606.", "10090.")
    links["protein2"] = links.protein2.str.replace("9606.", "10090.")
    path = tmp_path / "10090.protein.links.full.v12.5.txt"
    links.to_csv(path, sep=" ", index=False)
    code, out, err = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links), _params(tmp_path / "f.json", {}), capsys)
    assert code == 2
    assert "only 9606 and 4932" in err
    assert not out.exists()


def test_refuses_non_full_links(tmp_path, data_dir, capsys):
    links = _sample(data_dir).head(20)[["protein1", "protein2", "combined_score"]]
    path = tmp_path / "9606.protein.links.v12.5.txt"
    links.to_csv(path, sep=" ", index=False)
    code, out, err = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links), _params(tmp_path / "f.json", {}), capsys)
    assert code == 2
    assert "protein.links.full" in err
    assert not out.exists()


def test_identity_when_params_empty(tmp_path, data_dir, capsys):
    path = data_dir / "9606.protein.links.full.v12.5.txt.gz"
    links = _sample(data_dir)
    code, out, err = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links), _params(tmp_path / "f.json", {}), capsys)
    assert code == 0
    res = pd.read_csv(out, sep="\t")
    assert list(res.columns) == [*links.columns, "adjusted_combined_score"]
    assert (res.adjusted_combined_score == recombine(links, FUNCTIONAL_GROUPS)).all()
    assert err.strip().splitlines()[-1].startswith("adjusted 0 pairs; ")
    assert "no correction shipped for 9606 functional" in err  # final review I4


def _textmining_params():
    up = {"little": [1.0, 1.0], "typical": [0.0, 1.0], "well": [1.0, 1.0]}
    return {"9606": {"functional": {"textmining": up}}}


def test_missing_pubcount_left_unadjusted(tmp_path, data_dir, capsys):
    path = data_dir / "9606.protein.links.full.v12.5.txt.gz"
    links = _sample(data_dir)
    gone = {links[links.textmining > 0].protein1.iloc[0]}
    code, out, err = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links, missing=gone),
                          _params(tmp_path / "f.json", _textmining_params()), capsys)
    assert code == 0
    res = pd.read_csv(out, sep="\t")
    base = recombine(res, FUNCTIONAL_GROUPS)
    touched = (res.protein1.isin(gone)) | (res.protein2.isin(gone))
    assert touched.any()
    assert (res.adjusted_combined_score[touched] == base[touched]).all()
    assert (res.adjusted_combined_score[~touched & (res.textmining >= 150)] != base[~touched & (res.textmining >= 150)]).any()
    last = err.strip().splitlines()[-1]
    assert last.startswith("adjusted ") and last.endswith("proteins without publication count left unadjusted")
    assert "; 1 proteins without" in last


def test_roundtrip_on_sample(tmp_path, data_dir, capsys):
    links = _sample(data_dir, 4932)
    path = tmp_path / "4932.protein.links.full.v12.5.txt.gz"
    with gzip.open(path, "wt") as fh:
        links.to_csv(fh, sep=" ", index=False)
    code, out, _ = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links), _params(tmp_path / "f.json", {}), capsys)
    assert code == 0
    res = pd.read_csv(out, sep="\t")
    pd.testing.assert_frame_equal(res[links.columns], links)


def test_physical_file_accepted(tmp_path, data_dir, capsys):
    path = data_dir / "9606.protein.physical.links.full.v12.5.txt.gz"
    links = pd.read_csv(path, sep=" ")
    code, out, _ = _run(tmp_path, path, _pubcounts(tmp_path / "p.tsv", links), _params(tmp_path / "f.json", {}), capsys)
    assert code == 0 and len(pd.read_csv(out, sep="\t")) == len(links)
