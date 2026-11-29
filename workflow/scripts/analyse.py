import pickle

import pandas as pd

from mpn.analysis import run_analysis, write_tables

refs = [pickle.load(open(p, "rb")) for p in snakemake.input.refs]
scores = [pd.read_parquet(p) for p in snakemake.input.scores]
study = [pd.read_csv(p, sep="\t") for p in snakemake.input.study]
tables = run_analysis(snakemake.params.spec, refs, scores, study, snakemake.params.channels,
                      reps=snakemake.params.reps, seed=snakemake.params.seed)
write_tables(tables, snakemake.params.outdir, snakemake.wildcards.analysis)
