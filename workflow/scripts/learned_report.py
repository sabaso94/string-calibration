from pathlib import Path

from mpn.figures import fig6_learned, learned_md, load_learned

tables = load_learned(snakemake.params.results)
fig6_learned(tables).savefig(snakemake.output.fig, dpi=160)
Path(snakemake.output.md).write_text(learned_md(tables))
