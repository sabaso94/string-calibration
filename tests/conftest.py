from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"


@pytest.fixture
def data_dir() -> Path:
    return DATA


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def sample_run(tmp_path_factory) -> Path:
    """Run the sample-file pipeline once (tables and fix) and return its results folder."""
    import subprocess

    out = tmp_path_factory.mktemp("sample")
    for target in ("all_tables", "fix"):
        subprocess.run(
            ["snakemake", "-s", str(ROOT / "workflow" / "Snakefile"), "--directory", str(ROOT), "-c4", target,
             "--config", "run=sample", f"results_dir={out}"],
            check=True, capture_output=True, text=True,
        )
    return out / "sample"
