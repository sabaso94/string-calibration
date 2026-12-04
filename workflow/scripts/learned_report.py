from pathlib import Path

import pandas as pd

from mpn.figures import fig6_learned, learned_md, load_learned

tables = load_learned(snakemake.params.results)
tables["channel_gaps"] = pd.read_csv(snakemake.input.gaps, sep="\t")
fig6_learned(tables).savefig(snakemake.output.fig, dpi=160)
Path(snakemake.output.md).write_text(learned_md(tables))
