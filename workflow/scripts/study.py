import pandas as pd

from mpn.analysis import study_table

aliases = pd.read_csv(snakemake.input.aliases, sep="\t", dtype=str)
g2p = pd.read_csv(snakemake.input.g2p, sep="\t")
study_table(aliases, g2p, snakemake.params.g2p_taxid, snakemake.params.max_genes).to_csv(
    snakemake.output[0], sep="\t", index=False)
