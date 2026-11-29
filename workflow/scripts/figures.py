from mpn import figures

tables = figures.load_tables(snakemake.params.results)
for name, path in zip(("fig1_kegg", "fig2_headline", "fig3_supporting", "fig4_fix"), snakemake.output):
    getattr(figures, name)(tables).savefig(path, dpi=160)
