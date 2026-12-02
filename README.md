# string-calibration

An independent calibration audit of STRING 12.5 confidence scores for human and yeast.

**The question:** at the same STRING score, are links of little-studied proteins confirmed as often as links of well-studied proteins?

**The answer so far**, as a [same-score odds ratio](GLOSSARY.md) of little- against well-studied proteins, matched on annotation depth, with 95% protein-level bootstrap intervals:

- **Human functional links, graded on Reactome.** At the same STRING score, the odds that a link of a little-studied protein is confirmed by the reference are 3.07 times the odds for a link of a well-studied protein (95% interval 2.66–3.53). This result holds in every sensitivity run.
- **Human physical links, graded on CORUM-strict.** The same ratio is 5.75 (3.72–8.03), but it falls to 1.36 (0.66–2.60) when study is counted with all papers, including large-scale screens.
- **Yeast functional links, graded on GO biological process.** The ratio is 0.76 (0.67–0.86), and 0.99 (0.87–1.11) when study is counted with all papers.

![Reliability curves by study group on the three headline references, and the same-score odds ratios](figures/fig2_headline.png)

So one of the three declared comparisons shows a stable gap: on Reactome, a human link of a little-studied protein is confirmed more often than its score suggests, relative to a link of a well-studied protein. Without matching on annotation depth the ratio is smaller (1.65) but points the same way. All sensitivity runs are under [Robustness](#robustness).

**What this measures, and what it does not.** The ratio compares a score with a reference, so a gap can come from either side. Reactome covers 8.7% of little-studied human proteins against 78% of well-studied ones, and its curators may read the same papers as STRING's text mining. The headline measures the gap; a [prospective check](#a-prospective-check-is-the-gap-in-the-score-or-in-the-reference) on screens that publish what they tested asks which side it lies on.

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

### A prospective check: is the gap in the score or in the reference?

A gap against a curated reference can come from the reference. To separate the two, an older score, STRING v11.5, is graded on two protein-interaction screens that STRING imported only in v12.0: OpenCell and the baits that were new in BioPlex 3.0. Unlike a curated reference, a screen says which pairs it tested, so an unreported pair was tested and not detected. The design and the reading of every outcome were committed before any score was compared with a screen ([docs/prospective-design.md](docs/prospective-design.md)).

The score is split in two: a **literature** score (experiments and text mining) and a **literature-free** score (co-expression, co-occurrence, gene fusion and neighbourhood). The literature-free score is the control: it is built without papers, so a gap there would mean the screen itself favours one study group.

| Reference | Literature score | Literature-free score (control) |
|---|---|---|
| Reactome (curated) | 2.69 (2.33–3.08) | 1.37 (1.03–1.84) |
| BioPlex 3.0, new baits | 1.46 (1.11–1.91) | 1.04 (0.62–1.69) |
| OpenCell | 1.91 (1.38–2.58) | 0.43 (0.24–0.72) |

Same-score odds ratios of little- against well-studied proteins on STRING v11.5 scores without database evidence, with 95% intervals; publication counts stop at mid-2020. Reactome rows are matched on annotation depth, screen rows on protein abundance in HEK293 cells.

![The prospective check: odds ratios on Reactome and on two screens](figures/fig5_prospective.png)

- **BioPlex 3.0 matches the pattern predicted for a gap in the score.** At the same literature score, a link of a little-studied protein was later detected with 1.46 times the odds of a link of a well-studied protein, and the control shows no gap.
- **OpenCell cannot decide.** Its literature score shows a gap in the same direction, but its control fails: the literature-free score shows a gap the other way. Under the rule fixed in advance, a failed control means the screen is not read.
- **The gap on the screen is smaller than on Reactome** (1.46 against 2.69). This is what one would see if part of the Reactome gap lies in the score and part in the reference; the check does not measure the split.

No gap on the literature score of both screens would have pointed to the reference instead. Every odds ratio, count and curve is in [docs/prospective.md](docs/prospective.md).

### An exploratory correction

As an exploration, the pipeline also fits a per-group logistic adjustment of each channel's score and recombines the adjusted channels with STRING's own rule, fitted and tested on disjoint proteins (5-fold split). On held-out proteins it narrows the human gaps (Reactome 3.00 to 1.19, 0.97–1.43; CORUM-strict 5.40 to 1.35, 0.75–2.21); in yeast it overshoots and is rejected. It is not offered as a replacement score: it is fitted on Reactome, where the gap is larger than on the screen, so it would probably correct too much. Details are in [docs/results.md](docs/results.md).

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
- Publication counts in the main audit are not cut off at STRING's data freeze; in the prospective check they stop at PubMed ID 32,600,000 (1 July 2020), which approximates a date cut because PubMed IDs are assigned roughly in date order.
- In the prospective check, an unreported pair was tested and not detected, which is not proof of absence; affinity purification detects abundant proteins more easily, so the comparison is matched on abundance. The check rests on one cell line (HEK293) and on one screen with a clean control. The literature-free channels use no papers as evidence, but STRING calibrates them against KEGG.
- Removing the database channel removes copied pairs from the held-out and in-sample references, but not their influence on how STRING fitted its other channels.
- Network embeddings were not used for the exploratory correction: they are computed from the network being audited and would carry its patterns back in.

## Reproduce

```bash
uv sync
uv run snakemake -c16 all fix   # downloads, checks checksums, runs every analysis and the exploratory correction, writes figures/ and docs/
uv run snakemake -c4 prospective   # the prospective check: STRING v11.5 against OpenCell and BioPlex 3.0
uv run pytest                   # unit tests and a run of the whole pipeline on the sample files in tests/data
```

STRING 12.5, Reactome 98, Complex Portal (20 November 2026) and GO (5 August 2026) come from versioned downloads and are pinned by SHA-256 in `config/manifest.tsv`; a changed file stops the run before any analysis. gene2pubmed and CORUM have no versioned download: they are pinned to the copies fetched on 29 November 2026, so a fresh download fails the checksum once the upstream file changes. The OpenCell, BioPlex and PaxDb files are pinned the same way to the copies fetched on 2 December 2026. KEGG is fetched live and is not pinned. The prospective check has no sample files: its tests run on synthetic screens, including one with a planted gap that must be recovered and one with shuffled study groups that must show none. Everything runs on a CPU; once the inputs are downloaded, the full run takes about 10 minutes on 16 cores.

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

Code: MIT licence. Terms used throughout are defined in [GLOSSARY.md](GLOSSARY.md).
