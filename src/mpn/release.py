"""Release assets: adjusted score files, focused publication counts and the data licence."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from mpn.cli import recalibrate

LICENSE_DATA = """Adjusted STRING score files and focused publication counts

These files are derived from STRING 12.5 (https://string-db.org), which is
distributed under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0), and from NCBI gene2pubmed (public domain). They are released under
the same licence, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).

Please credit STRING when using them:
Szklarczyk D, et al. The STRING database in 2025: protein networks with
directionality of regulation. Nucleic Acids Research 53, D730-D737 (2025).

Columns: every column of the STRING 12.5 links file, unchanged, plus
adjusted_combined_score (0-1000), produced by mpn-recalibrate with the
fix_params.json shipped alongside. Rows are as in STRING (both directions).
"""


def focused_counts_table(study: pd.DataFrame) -> pd.DataFrame:
    return study.rename(columns={"protein": "string_protein_id", "focused": "focused_count"})[
        ["string_protein_id", "focused_count"]]


def adjusted_file(links: Path, counts: pd.DataFrame, params: Path, out: Path) -> None:
    df, _, _ = recalibrate(pd.read_csv(links, sep=" "), counts, params)
    df.to_csv(out, sep="\t", index=False)


def write_license(path: Path) -> None:
    Path(path).write_text(LICENSE_DATA)


ADJUSTED = {("9606", "functional"): ("9606.protein.links.full", "9606.protein.links.adjusted"),
            ("4932", "functional"): ("4932.protein.links.full", "4932.protein.links.adjusted"),
            ("9606", "physical"): ("9606.protein.physical.links.full", "9606.protein.physical.links.adjusted")}


def build_release(raw: Path, study: dict[str, Path], params_path: Path, out: Path) -> list[str]:
    """Write the release assets into ``out``. An adjusted score file is written only for an
    organism and network whose correction was accepted (non-empty parameters)."""
    import json
    import shutil

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    params = json.loads(Path(params_path).read_text())
    counts = {}
    for org, path in study.items():
        counts[org] = focused_counts_table(pd.read_csv(path, sep="\t"))
        counts[org].to_csv(out / f"{org}.focused_counts.tsv", sep="\t", index=False)
    written = []
    for (org, net), (src, dst) in ADJUSTED.items():
        if params.get(org, {}).get(net):
            adjusted_file(Path(raw) / f"{src}.v12.5.txt.gz", counts[org], params_path, out / f"{dst}.v12.5.txt.gz")
            written.append(dst)
    shutil.copy(params_path, out / "fix_params.json")
    write_license(out / "LICENSE-DATA")
    return written
