# Learned combination: design and predictions

Written and committed before any model was trained. The git history of this file is the record.

## Question

STRING combines its evidence channels with a fixed formula that treats them as independent. Given the same channel scores, does a model that learns the combination from a reference:

1. rank true links better,
2. give better-calibrated scores,
3. change the gap between little- and well-studied proteins at the same score?

## Data

- **Pairs.** The listed pairs of the headline Reactome analysis: human pairs in which both proteins are in Reactome and the STRING 12.5 score without database evidence is at least 150.
- **Label.** True when the two proteins share a Reactome pathway, as in the main audit.
- **Inputs.** The six channel scores that STRING's formula uses once the database channel is removed: neighbourhood, fusion, co-occurrence, co-expression, experiments and text mining (direct and transferred evidence already combined per channel). No protein identity, no publication count, no study group.

## Scores compared

| Score | What it is |
|---|---|
| STRING | The score without database evidence, as published. |
| Recalibrated | A logistic regression on logit(STRING score). It can only stretch or shift the STRING score, so it keeps STRING's ranking. It is the fair baseline: STRING is calibrated on KEGG and the label here is Reactome. |
| Learned | Gradient-boosted trees (scikit-learn `HistGradientBoostingClassifier`, log loss) on the six channel scores, constrained so that more evidence in any channel never lowers the score. |

Hyperparameters are fixed here and not tuned: 200 trees, learning rate 0.1, at most 31 leaves, no early stopping, seed 20261201.

## Train and test split

Proteins, not pairs, are split into 5 folds (seed 20261201). A pair is scored by a model trained only on pairs in which neither protein shares a fold with either protein of that pair. That needs 15 models (one per pair of folds). Every listed pair gets one prediction, from a model that has seen neither of its proteins. The recalibrated score is fitted on the same splits.

Predictions are truncated to integers on the 1–999 scale so that all three scores are graded by the same code.

## Measures

On the held-out predictions of all listed pairs:

- **Ranking:** average precision and AUROC.
- **Calibration:** Brier score and the reliability curve.
- **Study gap:** the same-score odds ratio of little- against well-studied, matched on annotation depth, from the model of the main audit.

Intervals come from the protein-level Poisson bootstrap of the main audit (1,000 replicates, seed 20261201) applied to the held-out predictions. The models are not refitted in each replicate, so the intervals do not include the variation from training.

## Predictions

- **Checks.** The gap for the STRING score must equal the headline value (3.07), because the pairs and the model are the same. The gap for the recalibrated score must be close to it, because recalibration is a monotone change of the score.
- **Ranking.** The learned score ranks better than STRING: the interval of the difference in average precision excludes 0. I expect a modest gain, because the channels are not equally reliable on Reactome and are not independent.
- **Calibration.** Both the recalibrated and the learned score have a lower Brier score than STRING. The learned score is at least as good as the recalibrated one.
- **Study gap.** The learned score still shows a gap above 1 (interval excludes 1). The model sees no study information, and the main audit found the gap in several channels separately, so reweighting channels should not remove it. A gap that disappears would mean the gap comes from how the channels are combined, which would be the more useful finding for STRING.

## Not claimed

- The learned score is trained and tested on Reactome. Reactome may itself cover well-studied proteins differently (see the prospective check), so a better score here means better agreement with Reactome, not a better score in general.
- This is not a proposal to replace STRING's formula.

## Already looked at

- The number of listed pairs (about 2.19 million) and of proteins (8,876).
- The range of each channel score.

No model had been trained when this file was committed.

## Addendum: transfer test and channel importance

Added after the first results ([learned.md](learned.md)) and committed before either of the two analyses below was run. The first results leave two questions open: whether the better ranking is only a better fit to Reactome, and why the study gap grows.

### Transfer test

- **Question.** Does the model trained on Reactome also rank better on a reference it was not trained on?
- **References.** KEGG pathways (human) and CORUM-strict complexes (human), both built as in the main audit and both graded on the same functional scores without database evidence. KEGG is a second curated pathway database. CORUM-strict is a different kind of truth: membership of the same protein complex.
- **Models.** The 15 Reactome models of the first analysis, unchanged. A pair is scored by a model whose training pairs contain neither of its proteins; proteins that are not in Reactome were never seen by any model. Nothing is fitted on the transfer references.
- **Measures.** Average precision and AUROC, with the protein-level bootstrap over the proteins of the transfer reference. Calibration is reported but not compared: STRING is calibrated on KEGG, and the learned and rescaled scores are fitted to Reactome's share of true pairs, which differs from KEGG's and CORUM's.
- **Predictions.** On KEGG the learned score ranks better than STRING (the interval of the difference in average precision excludes 0), by less than on Reactome. On CORUM-strict I expect a gain as well but am less sure, because complexes reward experimental evidence more than pathways do. A gain on neither reference would mean the model mainly learned Reactome.
- **Limit.** KEGG and Reactome are both curated from the literature and share many pairs, so KEGG is a weak test of independence. CORUM-strict is the harder one.

### Channel importance

- **Question.** Which channels does each score rely on, and does that explain why the study gap grows?
- **Method.** On the held-out Reactome pairs, one channel at a time is shuffled between pairs, and the score is computed again: with STRING's formula, and with the held-out model. The importance of a channel is the drop in average precision. For this comparison the STRING score is recombined from the six channel scores, which differs slightly from the published score because each channel score is already truncated; the agreement is reported.
- **Summary measure.** The literature share: the drop for experiments plus the drop for text mining, divided by the sum of the drops over all six channels.
- **Prediction.** The literature share is higher for the learned score than for STRING's formula (the interval of the difference excludes 0). The prospective check found the study gap mainly in the literature channels, so a model that leans more on them should show a larger gap. If the literature share is not higher, the growth of the gap is not explained by this analysis and will be reported as unexplained.
- **Limit.** Shuffling one channel at a time is a rough guide when channels are correlated.

### Already looked at

The first results in [learned.md](learned.md), and the per-channel study gaps of the main audit ([results.md](results.md)). No transfer score and no channel importance had been computed when this addendum was committed.
