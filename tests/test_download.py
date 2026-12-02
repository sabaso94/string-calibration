import hashlib
from pathlib import Path

import pytest

from mpn.download import ChecksumError, load_manifest, verify

ROOT = Path(__file__).resolve().parents[1]

# Every input named in the design (spec section 4), by local file name.
EXPECTED_INPUTS = [
    *(
        f"{taxid}.protein.{kind}.v12.5.txt.gz"
        for taxid in (9606, 4932)
        for kind in ("links.full", "physical.links.full", "info", "aliases")
    ),
    "combine_subscores.v2.py.txt",
    # The prospective check (docs/prospective-design.md).
    "9606.protein.links.full.v11.5.txt.gz",
    "9606.protein.aliases.v11.5.txt.gz",
    "opencell-protein-interactions.csv",
    "BioPlex_3.0_293T_DirectedEdges.tsv",
    "BioPlex_3p0_293T_baitList.tsv",
    "BioPlex_2p0_293T_baitList.tsv",
    "BioPlex_293T_Network_10K_Dec_2019.tsv",
    "BioPlex_interactionList_v4a.tsv",
    "9606-HEK293_Geiger_2012.txt",
    "UniProt2Reactome.txt",
    "corum_humanComplexes.txt",
    "complexportal_9606.tsv",
    "complexportal_559292.tsv",
    "sgd.gaf.gz",
    "goa_human.gaf.gz",
    "go-basic.obo",
    "kegg_hsa_pathway.tsv",
    "kegg_sce_pathway.tsv",
    "gene2pubmed.gz",
]


def _file_with_known_hash(tmp_path: Path) -> tuple[Path, str]:
    path = tmp_path / "x.txt"
    path.write_bytes(b"STRING 12.5\n")
    return path, hashlib.sha256(b"STRING 12.5\n").hexdigest()


def test_verify_passes_on_match(tmp_path):
    path, digest = _file_with_known_hash(tmp_path)
    verify(path, digest)


def test_verify_raises_on_mismatch(tmp_path):
    path, digest = _file_with_known_hash(tmp_path)
    wrong = "0" * 64
    with pytest.raises(ChecksumError) as err:
        verify(path, wrong)
    assert err.value.expected == wrong
    assert err.value.actual == digest
    assert "x.txt" in str(err.value)


def test_manifest_has_all_inputs():
    manifest = load_manifest(ROOT / "config" / "manifest.tsv")
    assert list(manifest.columns) == ["file", "url", "sha256"]
    assert sorted(manifest["file"]) == sorted(EXPECTED_INPUTS)
    kegg = manifest["file"].str.startswith("kegg_")
    assert (manifest.loc[kegg, "sha256"] == "-").all()
    assert manifest.loc[~kegg, "sha256"].str.fullmatch(r"[0-9a-f]{64}").all()


def test_ensure_fails_loudly_on_changed_local_file(tmp_path):
    from mpn.download import ensure

    path, _ = _file_with_known_hash(tmp_path)
    with pytest.raises(ChecksumError):
        ensure(path, url="http://invalid.invalid/never-fetched", sha256="1" * 64)


def test_ensure_keeps_verified_file(tmp_path):
    from mpn.download import ensure

    path, digest = _file_with_known_hash(tmp_path)
    ensure(path, url="http://invalid.invalid/never-fetched", sha256=digest)
    assert path.read_bytes() == b"STRING 12.5\n"


def _dry_run(tmp_path: Path, present: list[str]) -> str:
    import subprocess

    raw = tmp_path / "raw"
    raw.mkdir()
    rows = ["file\turl\tsha256"]
    for name in ["a.txt", "b.txt", "c.txt"]:
        content = name.encode()
        rows.append(f"{name}\thttp://invalid.invalid/{name}\t{hashlib.sha256(content).hexdigest()}")
        if name in present:
            (raw / name).write_bytes(content)
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("\n".join(rows) + "\n")
    out = subprocess.run(
        ["snakemake", "-s", str(ROOT / "workflow" / "Snakefile"), "-n",
         "--directory", str(ROOT), "downloads",
         "--config", f"raw_dir={raw}", f"manifest={manifest}"],
        capture_output=True, text=True, check=True,
    )
    return out.stdout + out.stderr


def test_download_rule_touches_only_missing_files(tmp_path):
    # One job per missing file: present files are never scheduled, so a failed
    # download can never make Snakemake delete inputs that were already there.
    log = _dry_run(tmp_path, present=["a.txt", "c.txt"])
    import re

    counts = {int(n) for n in re.findall(r"^download_file\s+(\d+)\s*$", log, re.M)}
    assert counts == {1}
    outputs = re.findall(r"^\s*output: (.+)$", log, re.M)
    assert [Path(o).name for o in outputs] == ["b.txt"]
