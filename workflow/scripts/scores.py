from mpn.analysis import score_table

score_table(snakemake.input.links, snakemake.wildcards.network).to_parquet(snakemake.output[0], index=False)
