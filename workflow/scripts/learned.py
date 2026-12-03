import pickle

import pandas as pd

from mpn import learned

p = snakemake.params
tables = learned.run(pickle.load(open(snakemake.input.ref, "rb")), pd.read_parquet(snakemake.input.scores),
                     pd.read_csv(snakemake.input.study, sep="\t"), p.channels, k=p.k, reps=p.reps, seed=p.seed)
for name, path in zip(("metrics", "or", "reliability", "counts"), snakemake.output):
    tables[name].to_csv(path, sep="\t", index=False)
