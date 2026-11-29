import json
import pickle

import pandas as pd

from mpn.fix import fix_target

t = snakemake.params.target
refs = {}
for role, path in zip(("fit", "second", "check"), snakemake.input.refs):
    refs[t[role]] = pickle.load(open(path, "rb"))
out = fix_target(t, refs, pd.read_parquet(snakemake.input.scores), pd.read_csv(snakemake.input.study, sep="\t"),
                 pd.read_csv(snakemake.input.channel_or, sep="\t"), pd.read_csv(snakemake.input.headline_or, sep="\t"),
                 reps=snakemake.params.reps, seed=snakemake.params.seed, k=snakemake.params.k)
json.dump(out["params"], open(snakemake.output.params, "w"), indent=2)
out["or"].to_csv(snakemake.output.odds, sep="\t", index=False)
out["reliability"].to_csv(snakemake.output.rel, sep="\t", index=False)
report = {**out["report"], "rejected_params": json.dumps(out["rejected"])}
pd.DataFrame({"key": list(report), "value": [str(v) for v in report.values()]}).to_csv(
    snakemake.output.report, sep="\t", index=False)
