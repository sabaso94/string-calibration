from pathlib import Path

from mpn.figures import load_tables, results_md

Path(snakemake.output[0]).write_text(results_md(load_tables(snakemake.params.results)))
