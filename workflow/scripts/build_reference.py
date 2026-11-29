import pickle

from mpn.analysis import build_reference

ref = build_reference(snakemake.wildcards.ref, snakemake.params.spec, snakemake.params.raw, snakemake.params.cfg)
with open(snakemake.output[0], "wb") as fh:
    pickle.dump(ref, fh)
