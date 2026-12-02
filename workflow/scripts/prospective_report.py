from pathlib import Path

from mpn.figures import fig5_prospective, load_prospective, prospective_md

tables = load_prospective(snakemake.params.results)
fig5_prospective(tables).savefig(snakemake.output.fig, dpi=160)
Path(snakemake.output.md).write_text(prospective_md(tables))
