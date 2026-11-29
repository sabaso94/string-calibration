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
