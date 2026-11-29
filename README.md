# string-calibration

An independent calibration audit of STRING 12.5 confidence scores for human and yeast.

**The question:** at the same STRING score, are links of little-studied proteins confirmed as often as links of well-studied proteins?

**The answer**, as a [same-score odds ratio](GLOSSARY.md) of little- against well-studied proteins, matched on annotation depth, with 95% protein-level bootstrap intervals:

- Human functional links, graded on Reactome: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 3.07 times the odds for a link of a well-studied protein (95% interval 2.66–3.53).
- Human physical links, graded on CORUM-strict: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 5.75 times the odds for a link of a well-studied protein (95% interval 3.72–8.03).
- Yeast functional links, graded on GO biological process: At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 0.76 times the odds for a link of a well-studied protein (95% interval 0.67–0.86).

![Reliability curves by study group on the three headline references, and the same-score odds ratios](figures/fig2_headline.png)

In human, links of little-studied proteins are confirmed by the reference with higher odds than links of well-studied proteins at the same score; in yeast the difference is smaller and points the other way. Without matching on annotation depth the human ratios are smaller (1.65 on Reactome, 3.35 on CORUM-strict) but in the same direction. Only the Reactome result holds under every sensitivity run (see [Robustness](#robustness)).

## Methods in brief

- **Scores.** STRING's combination rule was reimplemented from the per-channel scores; it matches the published combined score within ±1 for 99.6–100% of pairs (never more than 3 apart). References that STRING imports are graded on the score with the database channel set to zero.
- **References and pairs.** Every pair of proteins that both appear in a reference is an eligible pair; it is true if the two share a pathway, term or complex, and unsupported otherwise. Eligible pairs that STRING does not list, or that fall below 150, form a separate below-150 group. Pathway and term sets are limited to 3–100 proteins.
- **Study groups.** Proteins are ranked by focused publication count (gene2pubmed papers that mention at most 100 genes of the organism) and split 25/50/25% within each organism: in human ≤ 7, 8–77 and ≥ 78 papers, in yeast ≤ 7, 8–47 and ≥ 48. A pair takes the group of its less-studied protein.
- **Model.** On listed pairs, a binomial GLM `logit P(true) = a + b·logit(score) + c·[group]`, plus annotation-depth bins (1, 2–3, 4+ sets for the less-annotated protein) in the depth-matched version. The same-score odds ratio is exp(c).
- **Uncertainty.** A protein-level Poisson bootstrap: each protein gets a Poisson(1) weight, each pair the product of its two proteins' weights; 1,000 replicates, 95% percentile intervals. No p-values.
- **Declared in advance.** The headline contrast (little- against well-studied, depth-matched, on the three references above) was fixed in `config/analyses.yaml` before any result was computed.

| Network | Organism | Reference | Relation to STRING | Score graded |
|---|---|---|---|---|
| Functional | Human | Reactome 98, curated pathways | imported, not fitted on (held-out) | without database evidence |
| Physical | Human | CORUM 5.0, with every pair that shares a Complex Portal or GO complex removed (CORUM-strict) | not used (independent) | recomputed |
| Functional | Yeast | GO biological process, no IEA/ND annotations | not used (independent) | recomputed |
| Functional | Both | KEGG pathways | fitted on (in-sample): absolute check only | without database evidence |
| Physical | Both | Complex Portal | yeast fitted on (in-sample); human imported (held-out) | without database evidence |

Curves against a narrow reference sit well below the diagonal whatever the score's quality, because a reference holds only one kind of association. So the audit compares study groups **on the same reference**, and judges absolute calibration only against KEGG, the benchmark STRING itself uses.

### Against STRING's KEGG benchmark

Graded on KEGG, the score without database evidence rises monotonically with the share of true pairs in both organisms, but sits below the diagonal: pairs scored 900–999 are confirmed 72% of the time in human and 80% in yeast, and the count-weighted gap to the diagonal is 0.15 (human) and 0.19 (yeast). This audit's KEGG set differs from STRING's own benchmark: the database channel is removed, pathways are limited to 3–100 proteins, and every pair of KEGG proteins counts as eligible.

![KEGG curves for human and yeast](figures/fig1_kegg.png)

### Supporting tests

- **Text mining against experiments.** At the same channel score, text-mining links are confirmed with higher odds than experimental links on every reference: odds ratio 1.50 (1.38–1.63) on Reactome, 4.08 (3.47–4.79) on CORUM-strict, 2.45 (2.29–2.61) on GO biological process, 1.45 (1.33–1.60) and 1.88 (1.65–2.16) on KEGG human and yeast. Each channel's reliability curve is in [docs/results.md](docs/results.md).
- **Yeast against human for the physical score.** On Complex Portal, the yeast and human physical scores without database evidence are equally reliable: odds ratio 1.00 (0.78–1.29). Yeast Complex Portal is one of STRING's fitting references and human Complex Portal is not, so this compares an in-sample curve with a held-out one.

![Supporting tests: channels against experiments, and yeast against human](figures/fig3_supporting.png)

### A correction in STRING's own terms

Where a channel's own score differs between study groups at the same depth, a per-group logistic adjustment maps it onto the typical group's curve (the typical group is left unchanged), and the adjusted channels are recombined with STRING's own rule. It was fitted and tested on disjoint proteins (5-fold split; pairs crossing folds are dropped). It is shipped only if it also narrows the gap on a second reference of the same organism and does not worsen absolute calibration. For human functional links both checks use KEGG, which STRING fits on; for physical links both use human Complex Portal.

- **Human functional** (coexpression, experiments, text mining; fitted on Reactome): on held-out proteins the odds ratio falls from 3.00 to 1.19 (0.97–1.43); on KEGG from 2.17 to 0.88, with KEGG calibration error down from 0.149 to 0.116. Shipped. Co-occurrence was left out because its score does not rank pairs within groups well enough to be mapped.
- **Human physical** (experiments, text mining; fitted on CORUM-strict): held-out 5.40 to 1.35 (0.75–2.21); human Complex Portal 27.9 to 0.85. Shipped.
- **Yeast functional**: correcting the three channels one by one and recombining them overshoots (held-out 0.75 to 1.27; KEGG 1.33 to 2.44) and fails both checks. Not shipped.

What each shipped correction does to a score (for example, a human text-mining score of 400 for a pair of little-studied proteins becomes 574) is listed in [docs/results.md](docs/results.md).

![The correction before and after](figures/fig4_fix.png)

## Robustness

| Sensitivity run | Reactome (human) | CORUM-strict (human) | GO BP (yeast) |
|---|---|---|---|
| Headline | 3.07 (2.66–3.53) | 5.75 (3.72–8.03) | 0.76 (0.67–0.86) |
| Raw publication count instead of focused | 3.80 (3.29–4.33) | 1.36 (0.66–2.60) | 0.99 (0.87–1.11) |
| Sets of up to 200 proteins | 4.05 (3.48–4.74) | – | 0.59 (0.53–0.66) |
| Full CORUM instead of CORUM-strict | – | 7.97 (5.79–10.76) | – |
| Score without database evidence | (headline) | 5.64 (3.70–7.94) | 0.78 (0.68–0.88) |

The human Reactome gap holds in every run. The CORUM-strict and GO biological process results depend on how study is counted: with all papers, including large-scale screens, both intervals include 1. Plain (not depth-matched) odds ratios, AUROC by group, the below-150 group, both proteins' study groups, every reliability curve and every count are in [docs/results.md](docs/results.md).

## Limitations

- Every reference is incomplete. A pair that shares no pathway, term or complex counts as unsupported, not as false; this is why the audit compares groups rather than reading curve heights.
- **Shared literature.** A little-studied protein has few papers, and the papers that STRING's text mining reads may be the same papers the Reactome or CORUM curators used. Removing the database channel does not remove this dependence, and text mining shows the largest within-channel gap (5.11 on Reactome). Part of the human gap may therefore reflect shared sources rather than better evidence.
- The references are themselves study-biased (8.7% of little-studied human proteins are in Reactome, against 78% of well-studied ones). Comparisons are matched on annotation depth, which reduces but cannot remove that bias, and depth matching itself changes the ratios noticeably.
- Publication counts are not cut off at STRING's data freeze.
- Removing the database channel removes copied pairs from the held-out and in-sample references, but not their influence on how STRING fitted its other channels.
- The correction's acceptance checks for human links rest on KEGG (in-sample) and human Complex Portal (held-out), not on an independent reference.
- Network embeddings were not used for the correction: they are computed from the network being audited and would carry its patterns back in.

## Using the adjusted scores

Adjusted score files for human functional and human physical links, the focused publication counts for both organisms and the correction parameters are attached to the GitHub release (CC BY 4.0, crediting STRING). There is no yeast correction, so there is no yeast adjusted file. To adjust a STRING file yourself:

```bash
uv sync
uv run mpn-recalibrate --links 9606.protein.links.full.v12.5.txt.gz \
    --pubcounts 9606.focused_counts.tsv --params fix_params.json --out 9606.adjusted.tsv.gz
```

The output keeps every STRING column and adds `adjusted_combined_score`. Pairs with a protein missing from the publication counts keep their recomputed score. The tool accepts `protein.links.full` and `protein.physical.links.full` files for human (9606) and yeast (4932); for yeast it says that no correction was shipped and returns the recomputed score.

Human and yeast are built into the pipeline: the organism codes in `workflow/Snakefile`, the reference loaders in `src/mpn/references.py` and `src/mpn/analysis.py`, and the CLI's organism check. Fitting a correction for another organism means adding its references there and to `config/analyses.yaml` and `config/fix.yaml`.

## Reproduce

```bash
uv sync
uv run snakemake -c16 all fix   # downloads, checks checksums, runs every analysis and the correction, writes figures/ and docs/
uv run pytest                   # unit tests and a run of the whole pipeline on the sample files in tests/data
```

STRING 12.5, Reactome 98, Complex Portal (20 November 2026) and GO (5 August 2026) come from versioned downloads and are pinned by SHA-256 in `config/manifest.tsv`; a changed file stops the run before any analysis. gene2pubmed and CORUM have no versioned download: they are pinned to the copies fetched on 29 November 2026, so a fresh download fails the checksum once the upstream file changes. The focused publication counts used here are in the release. KEGG is fetched live and is not pinned. Everything runs on a CPU; once the inputs are downloaded, the full run takes about 10 minutes on 16 cores.

## Credits and licences

- **STRING 12.5**: Szklarczyk D, et al. The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Research* 53, D730–D737 (2025). CC BY 4.0.
- **Reactome** release 98, https://reactome.org. CC0.
- **CORUM** 5.0, https://mips.helmholtz-muenchen.de/corum. CC BY 4.0.
- **Complex Portal**, release of 20 November 2026, https://www.ebi.ac.uk/complexportal. CC0.
- **Gene Ontology** and SGD annotations, release of 5 August 2026, https://geneontology.org. CC BY 4.0.
- **KEGG**, https://www.kegg.jp. Academic use; KEGG data is fetched by the pipeline and never redistributed here.
- **NCBI gene2pubmed**, https://ftp.ncbi.nlm.nih.gov/gene/DATA/. Public domain.

Code: MIT licence. Terms used throughout are defined in [GLOSSARY.md](GLOSSARY.md).
