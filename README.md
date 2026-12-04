# string-calibration

An independent check of STRING confidence scores in human and yeast.

## Question

Do two links with the same STRING score have the same chance of being true, whether the proteins are well studied or little studied?

## Result

The table shows odds ratios at equal score, with 95% intervals. A value above 1 means that links of little-studied proteins are confirmed more often than links of well-studied proteins with the same score.

| Links (STRING 12.5) | Reference | Odds ratio |
|---|---|---|
| Human, functional | Reactome | 3.07 (2.66–3.53) |
| Human, physical | CORUM | 5.75 (3.72–8.03) |
| Yeast, functional | GO biological process | 0.76 (0.67–0.86) |

Only the Reactome result holds in every sensitivity run. The other two disappear when all papers are counted to measure how well a protein is studied.

![Reliability curves by study group, and the odds ratios](figures/fig2_headline.png)

## Is the difference in the score or in the reference?

Curated references such as Reactome cover well-studied proteins much better, so the difference could come from the reference.

To test this, an older score (STRING v11.5) was compared with two interaction screens that STRING added only later: BioPlex 3.0 and OpenCell. The score was split into a part based on the literature (experiments and text mining) and a part that uses no papers (for example co-expression). The second part is the control and should show no difference.

| Reference | Literature score | Control score |
|---|---|---|
| Reactome | 2.69 (2.33–3.08) | 1.37 (1.03–1.84) |
| BioPlex 3.0 | 1.46 (1.11–1.91) | 1.04 (0.62–1.69) |
| OpenCell | 1.91 (1.38–2.58) | 0.43 (0.24–0.72) |

![Odds ratios on Reactome and on the two screens](figures/fig5_prospective.png)

- On BioPlex, the literature score shows a difference and the control does not. This points to the score.
- On OpenCell, the control fails, so this screen is not interpreted.
- The difference on BioPlex is smaller than on Reactome, so the Reactome difference is probably partly in the score and partly in the reference.

The plan for this test was committed before the results were computed: [docs/prospective-design.md](docs/prospective-design.md).

## Does a learned combination do better?

STRING combines its evidence channels with a fixed formula. As a comparison, gradient-boosted trees were trained on the same six channel scores to predict Reactome links. Every pair was scored by a model that had seen neither of its proteins in training.

| Score | Average precision | Brier score | Odds ratio, little- vs well-studied |
|---|---|---|---|
| STRING formula | 0.339 | 0.124 | 3.07 (2.66–3.53) |
| STRING formula, rescaled to Reactome | 0.339 | 0.062 | 3.07 (2.66–3.53) |
| Learned combination | 0.393 | 0.059 | 3.83 (3.34–4.35) |

![Calibration of the three scores, the odds ratio of each, and what each score relies on](figures/fig6_learned.png)

- The learned score ranks true links better on Reactome.
- Most of the gain in calibration comes from rescaling the STRING score to Reactome. STRING is calibrated on KEGG, so the rescaled score is the fair baseline.
- The difference between little- and well-studied proteins does not shrink. It grows. A better combination of the channels does not remove it.

**Does the gain hold on other references?** The Reactome models were also graded on two references they were not trained on.

| Reference | STRING formula | Learned combination | Difference in average precision |
|---|---|---|---|
| Reactome (training reference) | 0.339 | 0.393 | 0.054 (0.048 to 0.060) |
| KEGG pathways | 0.376 | 0.408 | 0.032 (0.027 to 0.036) |
| CORUM complexes | 0.209 | 0.219 | 0.011 (0.001 to 0.022) |

- On KEGG, a second pathway database, about half of the gain remains.
- On protein complexes there is almost no gain, and the AUROC is lower than for STRING's formula (0.784 against 0.809). The model learned what makes two proteins share a pathway, not a better score in general.

**Why does the difference grow?** The plan predicted that the learned score relies more on the two literature channels (experiments and text mining). This prediction failed: their share of the importance is lower for the learned score (0.80) than for STRING's formula (0.87). The planned analysis therefore does not explain the growth. One observation made after seeing the results: the learned score relies more on text mining and on co-occurrence, and text mining is the channel with the largest difference between the two groups (5.11).

The plan for each of these analyses was committed before it was run: [docs/learned-design.md](docs/learned-design.md).

## Method

- STRING's rule for combining channel scores was reimplemented. It reproduces the published score within ±1 for at least 99.6% of pairs.
- Proteins are ranked by their number of papers in NCBI gene2pubmed. The lowest 25% are "little-studied" and the highest 25% are "well-studied".
- A logistic regression estimates the odds ratio between the two groups at equal score.
- Intervals come from a bootstrap over proteins (1,000 replicates).

Full results: [docs/results.md](docs/results.md), [docs/prospective.md](docs/prospective.md) and [docs/learned.md](docs/learned.md). Terms: [GLOSSARY.md](GLOSSARY.md).

## Limitations

- References are incomplete. A pair that is not in a reference is not necessarily false.
- Curators and STRING's text mining may read the same papers.
- The test on screens rests on one screen with a valid control, in one cell line.

## Run

```bash
uv sync
uv run snakemake -c16 all fix       # main analysis
uv run snakemake -c4 prospective    # test on screens
uv run snakemake -c16 learned       # learned combination
uv run pytest                       # tests
```

The pipeline downloads all inputs and checks them against the checksums in `config/manifest.tsv`. It runs on a CPU in about 35 minutes.

## Data

- STRING 12.5 and 11.5 (CC BY 4.0): Szklarczyk et al., *Nucleic Acids Research* 2025 and 2021.
- Reactome 98 (CC0), Complex Portal (CC0), CORUM 5.0 (CC BY 4.0), Gene Ontology (CC BY 4.0), NCBI gene2pubmed (public domain).
- KEGG, OpenCell (Cho et al., *Science* 2022), BioPlex 3.0 (Huttlin et al., *Cell* 2021) and PaxDb 5.0 are downloaded by the pipeline and not stored in this repository.

Code: MIT licence.
