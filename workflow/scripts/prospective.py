from mpn import prospective

p = snakemake.params
tables = prospective.run(p.raw, p.cfg["files"], taxid=9606, max_genes=p.max_genes, pmid_max=p.cfg["pmid_max"],
                         set_size=p.set_size, reps=p.reps, seed=p.seed)
for name, path in zip(("or", "reliability", "counts"), snakemake.output):
    tables[name].to_csv(path, sep="\t", index=False)
