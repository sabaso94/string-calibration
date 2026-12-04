import pickle

import pandas as pd

from mpn import learned

p = snakemake.params
tables = learned.run(pickle.load(open(snakemake.input.ref, "rb")), pd.read_parquet(snakemake.input.scores),
                     pd.read_csv(snakemake.input.study, sep="\t"), p.channels, k=p.k, reps=p.reps, seed=p.seed,
                     transfer=[pickle.load(open(f, "rb")) for f in snakemake.input.transfer])
for name, path in zip(p.tables, snakemake.output):
    tables[name].to_csv(path, sep="\t", index=False)
