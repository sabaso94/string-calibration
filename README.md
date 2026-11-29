# string-calibration

An independent calibration audit of STRING 12.5 confidence scores for human and yeast.

**The question:** at the same STRING score, are links of little-studied proteins confirmed as often as links of well-studied proteins?

**The answer**, as a [same-score odds ratio](GLOSSARY.md) of little- against well-studied proteins, matched on annotation depth, with 95% protein-level bootstrap intervals:

- Human functional links, graded on Reactome: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 3.07 times the odds for a link of a well-studied protein (95% interval 2.66–3.53).
- Human physical links, graded on CORUM-strict: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 5.23 times the odds for a link of a well-studied protein (95% interval 3.27–7.39).
- Yeast functional links, graded on GO biological process: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 0.76 times the odds for a link of a well-studied protein (95% interval 0.67–0.86).

![Reliability curves by study group on the three headline references, and the same-score odds ratios](figures/fig2_headline.png)

In human, a STRING score means more for a pair of little-studied proteins than for a pair of well-studied ones: the same score is reached with evidence that the references confirm more often. In yeast, the difference is smaller and points the other way. Only the human Reactome result holds under every sensitivity run (see [Robustness](#robustness)).

## What was measured

STRING describes its combined score as approximately the probability that an association exists. The audit checks that claim against reference sets that STRING either does not use or does not fit its scores on, and asks whether it holds equally across **study groups**: proteins ranked by how many focused papers mention them (bottom 25%, middle 50%, top 25% within each organism; in human ≤ 7, 8–77 and ≥ 78 papers, in yeast ≤ 7, 8–47 and ≥ 48).

Curves against a narrow reference sit well below the diagonal whatever the score's quality, because a reference holds only one kind of association. So the audit compares study groups **on the same reference**, and judges absolute calibration only against KEGG, the benchmark STRING itself uses.

| Network | Organism | Reference | Relation to STRING | Score graded |
|---|---|---|---|---|
| Functional | Human | Reactome 98, curated pathways | imported, not fitted on (held-out) | without database evidence |
| Physical | Human | CORUM 5.0, minus pairs shared with Complex Portal or GO complexes (CORUM-strict) | not used (independent) | recomputed |
| Functional | Yeast | GO biological process, no IEA/ND annotations | not used (independent) | recomputed |
| Functional | Both | KEGG pathways | fitted on (in-sample): absolute check only | without database evidence |
| Physical | Both | Complex Portal | yeast fitted on; human held-out | without database evidence |

### The pipeline reproduces STRING's benchmark

STRING's combination rule, reimplemented, matches the published combined score within ±1 for 99.6–100% of pairs (never more than 3 apart). Against KEGG, the score without database evidence rises steadily with the observed share of true pairs in both organisms.

![KEGG benchmark reproduced for human and yeast](figures/fig1_kegg.png)

### Supporting tests

- **Text mining against experiments.** At the same channel score, text-mining links are confirmed with higher odds than experimental links on every reference: odds ratio 1.50 (1.38–1.63) on Reactome, 3.40 (2.93–4.00) on CORUM-strict, 2.45 (2.29–2.61) on GO biological process, 1.45 (1.33–1.60) and 1.88 (1.65–2.16) on KEGG human and yeast. Each channel's curve is in [docs/results.md](docs/results.md).
- **Yeast against human for the physical score.** On Complex Portal, the yeast and human physical scores are equally reliable: odds ratio 1.00 (0.78–1.29).

![Supporting tests: channels against experiments, and yeast against human](figures/fig3_supporting.png)

### A correction STRING could adopt

Where a channel's own score drifts between study groups, a per-group logistic adjustment maps it onto the typical group's curve (the typical group is left unchanged), and the adjusted channels are recombined with STRING's own rule. It was fitted and tested on disjoint proteins (5-fold split; pairs crossing folds are dropped), and accepted only if it also narrows the gap on a second reference without worsening absolute calibration.

- **Human functional** (coexpression, co-occurrence, experiments, text mining; fitted on Reactome): on held-out proteins the odds ratio falls from 3.00 to 1.99; on KEGG from 2.17 to 1.45, with KEGG calibration error down from 0.149 to 0.132. Shipped.
- **Human physical** (experiments, text mining; fitted on CORUM-strict): held-out 4.97 to 2.29; human Complex Portal 27.9 to 2.23. Shipped.
- **Yeast functional**: the correction overshoots (held-out 0.75 to 1.64) and fails both checks. Not shipped.

![The correction before and after](figures/fig4_fix.png)

## Robustness

| Sensitivity run | Reactome (human) | CORUM-strict (human) | GO BP (yeast) |
|---|---|---|---|
| Headline | 3.07 (2.66–3.53) | 5.23 (3.27–7.39) | 0.76 (0.67–0.86) |
| Raw publication count instead of focused | 3.80 (3.29–4.33) | 1.14 (0.53–2.26) | 0.99 (0.87–1.11) |
| Sets of up to 200 proteins | 4.05 (3.48–4.74) | – | 0.59 (0.53–0.66) |
| Full CORUM instead of CORUM-strict | – | 7.97 (5.79–10.76) | – |
| Score without database evidence | (headline) | 5.40 (3.49–7.67) | 0.78 (0.68–0.88) |

The human Reactome gap holds in every run. The CORUM-strict and GO biological process results depend on how study is counted: with all papers, including large-scale screens, both intervals include 1. Plain (not depth-matched) odds ratios, AUROC by group, the below-150 group, both proteins' study groups and every count are in [docs/results.md](docs/results.md).

## Limitations

- Every reference is incomplete. A pair that shares no pathway, term or complex counts as unsupported, not as false; this is why the audit compares groups rather than reading curve heights.
- The references are themselves study-biased (8.7% of little-studied human proteins are in Reactome, against 78% of well-studied ones). Comparisons are matched on annotation depth, which reduces but cannot remove that bias.
- Publication counts are not cut off at STRING's data freeze.
- Removing the database channel removes copied pairs from the held-out and in-sample references, but not their influence on how STRING fitted its other channels.
- Network embeddings were not used for the correction: they are computed from the network being audited and would carry its patterns back in.

## Using the adjusted scores

Adjusted score files for human and yeast, focused publication counts and the correction parameters are attached to the GitHub release (CC BY 4.0, crediting STRING). To adjust a STRING file yourself:

```bash
uv sync
uv run mpn-recalibrate --links 9606.protein.links.full.v12.5.txt.gz \
    --pubcounts 9606.focused_counts.tsv --params fix_params.json --out 9606.adjusted.tsv.gz
```

The output keeps every STRING column and adds `adjusted_combined_score`. Pairs with a protein missing from the publication counts keep their recomputed score. The tool accepts `protein.links.full` and `protein.physical.links.full` files for human (9606) and yeast (4932) and refuses anything else; for another organism, add its references to `config/analyses.yaml` and `config/fix.yaml` and rerun the pipeline to fit its own parameters.

## Reproduce

```bash
uv sync
uv run snakemake -c16 all      # downloads, checks checksums, runs every analysis, writes figures/ and docs/
uv run pytest                  # unit tests and a run of the whole pipeline on the sample files in tests/data
```

Every input is pinned by SHA-256 in `config/manifest.tsv`, and a changed file stops the run before any analysis. gene2pubmed and CORUM have no versioned download, so a fresh download will differ from the pinned copy once they are updated; the focused publication counts used here are in the release. The headline analyses were declared in `config/analyses.yaml` before any result was computed. Everything runs on a CPU; once the inputs are downloaded, the full run takes about 10 minutes on 16 cores.

## Credits and licences

- **STRING 12.5**: Szklarczyk D, et al. The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Research* 53, D730–D737 (2025). CC BY 4.0.
- **Reactome** release 98, https://reactome.org. CC0.
- **CORUM** 5.0, https://mips.helmholtz-muenchen.de/corum. CC BY 4.0.
- **Complex Portal**, release of 20 November 2026, https://www.ebi.ac.uk/complexportal. CC0.
- **Gene Ontology** and SGD annotations, release of 5 August 2026, https://geneontology.org. CC BY 4.0.
- **KEGG**, https://www.kegg.jp. Academic use; KEGG data is fetched by the pipeline and never redistributed here.
- **NCBI gene2pubmed**, https://ftp.ncbi.nlm.nih.gov/gene/DATA/. Public domain.

Code: MIT licence. Terms used throughout are defined in [GLOSSARY.md](GLOSSARY.md).
