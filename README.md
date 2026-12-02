# string-calibration

An independent check of how well STRING confidence scores are calibrated, in human and yeast.

## Question

At the same STRING score, are links of little-studied proteins confirmed as often as links of well-studied proteins?

## Main result

Each number below is an odds ratio at equal score. A value above 1 means that links of little-studied proteins are confirmed more often than links of well-studied proteins with the same score. Brackets give 95% intervals.

| Links | Reference | Odds ratio | With all papers counted |
|---|---|---|---|
| Human, functional (STRING 12.5) | Reactome | 3.07 (2.66–3.53) | 3.80 (3.29–4.33) |
| Human, physical (STRING 12.5) | CORUM-strict | 5.75 (3.72–8.03) | 1.36 (0.66–2.60) |
| Yeast, functional (STRING 12.5) | GO biological process | 0.76 (0.67–0.86) | 0.99 (0.87–1.11) |

Only the Reactome result is stable. The other two disappear when a protein's study level is measured with all papers instead of focused papers (see [Methods](#methods)).

![Reliability curves by study group on the three references, and the odds ratios](figures/fig2_headline.png)

## Is the gap in the score or in the reference?

A gap against a curated reference could come from the reference itself: Reactome covers 78% of well-studied human proteins but only 8.7% of little-studied ones.

To find out, an older score (STRING v11.5) was graded on two protein-interaction screens that STRING imported only later, in v12.0: OpenCell and the new baits of BioPlex 3.0. A screen reports which pairs it tested, so a missing pair was tested and not detected. The score was split in two parts:

- **Literature score:** experiments and text mining.
- **Literature-free score:** co-expression, co-occurrence, gene fusion and neighbourhood. This is the control. It uses no papers, so it should show no gap.

The design and the interpretation of each possible outcome were committed before any result was computed ([docs/prospective-design.md](docs/prospective-design.md)).

| Reference | Literature score | Literature-free score (control) |
|---|---|---|
| Reactome | 2.69 (2.33–3.08) | 1.37 (1.03–1.84) |
| BioPlex 3.0, new baits | 1.46 (1.11–1.91) | 1.04 (0.62–1.69) |
| OpenCell | 1.91 (1.38–2.58) | 0.43 (0.24–0.72) |

![Odds ratios on Reactome and on the two screens](figures/fig5_prospective.png)

- **BioPlex 3.0:** the literature score shows a gap and the control does not. This is the pattern expected if the gap is in the score.
- **OpenCell:** the control fails (it shows a gap in the opposite direction), so this screen is not interpreted, as decided in advance.
- **Size:** the gap on BioPlex is smaller than on Reactome. This suggests that the Reactome gap is partly in the score and partly in the reference. The check does not measure how much of each.

Full numbers are in [docs/prospective.md](docs/prospective.md).

## Methods

- **Scores.** STRING's combination rule was reimplemented from the channel scores. It reproduces the published score within ±1 for 99.6–100% of pairs. References that STRING imports are graded on the score without the database channel.
- **Pairs.** Every pair of proteins that both appear in a reference is graded. A pair is true if the two proteins share a pathway, term or complex.
- **Study groups.** Proteins are ranked by the number of papers about them in NCBI gene2pubmed, counting only papers that mention at most 100 genes ("focused" papers). The lowest 25% are little-studied and the highest 25% are well-studied. A pair takes the group of its less-studied protein.
- **Model.** A logistic regression of "pair is true" on the score and the study group. Curated references are also matched on how many pathways or terms a protein has; screens are matched on protein abundance.
- **Uncertainty.** Bootstrap over proteins, 1,000 replicates. No p-values.
- **Declared in advance.** The three main comparisons were fixed in `config/analyses.yaml` before any result was computed.

| Reference | Used for | Relation to STRING |
|---|---|---|
| Reactome 98 | human functional links | imported, not used for fitting |
| CORUM 5.0 without pairs found in Complex Portal or GO ("CORUM-strict") | human physical links | not used |
| GO biological process, no IEA/ND annotations | yeast functional links | not used |
| KEGG | absolute calibration only | used for fitting |
| OpenCell, BioPlex 3.0 | prospective check | imported in v12.0, after the graded v11.5 score |

Terms are defined in [GLOSSARY.md](GLOSSARY.md).

## Other results

- **Absolute calibration on KEGG.** The score rises steadily with the share of true pairs but is somewhat too high: pairs scored 900–999 are confirmed 72% of the time in human and 80% in yeast.
- **Text mining against experiments.** At the same channel score, text-mining links are confirmed more often than experimental links on every reference (odds ratios from 1.45 to 4.08).
- **An exploratory correction.** A per-group adjustment of the channel scores narrows the human Reactome gap from 3.00 to 1.19 on held-out proteins. It is not offered as a replacement score: it is fitted on Reactome, where the gap is larger than on the screen, so it would probably correct too much.

All curves, counts and sensitivity runs are in [docs/results.md](docs/results.md).

## Limitations

- Every reference is incomplete. A pair without a shared pathway, term or complex is unsupported, not false. This is why the audit compares groups on the same reference.
- Curators and STRING's text mining may read the same papers, so part of the Reactome gap may reflect shared sources.
- The prospective check gives one clear answer from one screen in one cell line (HEK293). A pair that a screen did not detect is not proven absent.
- In the prospective check, papers are counted up to PubMed ID 32,600,000 (1 July 2020). This approximates a date cut, because PubMed IDs are assigned roughly in date order. The main audit uses all papers to date.
- The literature-free channels use no papers as evidence, but STRING calibrates them against KEGG.

## Reproduce

```bash
uv sync
uv run snakemake -c16 all fix       # main audit: figures/ and docs/results.md
uv run snakemake -c4 prospective    # prospective check: docs/prospective.md
uv run pytest                       # tests, including a run of the main pipeline on sample files
```

All inputs are downloaded by the pipeline and checked against SHA-256 values in `config/manifest.tsv`; a changed file stops the run. KEGG is the exception: it is fetched live. The prospective check is tested on synthetic screens: a planted gap must be recovered, and shuffled study groups must show none. Everything runs on a CPU. After the downloads, the main audit takes about 10 minutes on 16 cores and the prospective check about 9 minutes.

## Credits and licences

- **STRING 12.5**: Szklarczyk D, et al. The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Research* 53, D730–D737 (2025). CC BY 4.0.
- **STRING 11.5**: Szklarczyk D, et al. The STRING database in 2021. *Nucleic Acids Research* 49, D605–D612 (2021). CC BY 4.0.
- **OpenCell**: Cho NH, et al. *Science* 375, eabi6983 (2022), https://opencell.czbiohub.org. Fetched by the pipeline and never redistributed here.
- **BioPlex 3.0**: Huttlin EL, et al. *Cell* 184, 3022–3040 (2021), https://bioplex.hms.harvard.edu. Fetched by the pipeline and never redistributed here.
- **PaxDb 5.0**, HEK293 dataset of Geiger T, et al. *Molecular & Cellular Proteomics* 11, M111.014050 (2012), https://pax-db.org. Fetched by the pipeline and never redistributed here.
- **Reactome** release 98, https://reactome.org. CC0.
- **CORUM** 5.0, https://mips.helmholtz-muenchen.de/corum. CC BY 4.0.
- **Complex Portal**, release of 20 November 2026, https://www.ebi.ac.uk/complexportal. CC0.
- **Gene Ontology** and SGD annotations, release of 5 August 2026, https://geneontology.org. CC BY 4.0.
- **KEGG**, https://www.kegg.jp. Academic use; KEGG data is fetched by the pipeline and never redistributed here.
- **NCBI gene2pubmed**, https://ftp.ncbi.nlm.nih.gov/gene/DATA/. Public domain.

Code: MIT licence.
