# Prospective check: design and predictions

Written and committed before any score was compared with a screen. The git history of this file is the record.

## Question

The audit finds that, on Reactome, a human link of a little-studied protein is confirmed with higher odds than a link of a well-studied protein at the same STRING score. That gap can lie in the score or in the reference. This check asks which, using references that the graded score cannot have seen and that say which pairs they tested.

## Data

- **Score.** STRING v11.5, human, `protein.links.full`. Three scores are recombined from the channel columns with the v11.5 rule (co-occurrence and text mining are scaled by 1 − homology), always without the database channel:
  - *all evidence*: every remaining channel;
  - *literature*: experiments and text mining;
  - *literature-free*: neighbourhood, fusion, co-occurrence and co-expression.
  A pair is listed for a score when that score is at least 150.
- **Screens.** Two affinity-purification screens in HEK293 cells that STRING imported only in v12.0 (measured in STRING's archived files: the share of each screen's pairs with direct experimental evidence rises from about a third in v11.5 to 77–99% in v12.0).
  - *OpenCell.* Tested pairs: each tagged target against every protein the screen detected at least once. True: a reported target–interactor pair.
  - *BioPlex 3.0, new baits.* Baits on the 3.0 bait list that are not on the 2.0 bait list. Tested pairs: each new bait against every protein in the 3.0 network. True: a reported edge with that bait as the bait. Pairs already in the BioPlex 2.0 interaction list are removed.
- **Curated reference.** Reactome 98, built as in the main audit, graded on the same v11.5 scores.
- **Study groups.** Focused publication counts from gene2pubmed, restricted to PubMed IDs up to 32,600,000 (the IDs assigned on 1 July 2020; PubMed IDs are assigned roughly in date order, so this approximates a cut at mid-2020). Groups are the lowest 25%, middle 50% and highest 25% of v11.5 proteins with a Gene ID. A pair takes the group of its less-studied protein.
- **Abundance.** PaxDb, HEK293 (Geiger 2012). A pair takes the bin of its less abundant protein: not detected, lower half, upper half.

## Model

The model of the main audit: a binomial GLM on listed pairs, `logit P(true) = a + b·logit(score) + c·[group]`, with a protein-level Poisson bootstrap (1,000 replicates, seed 20261201). The quantity is the same-score odds ratio of little- against well-studied, exp(c). On the screens the model also holds the abundance bin; on Reactome it holds the annotation-depth bin, as in the headline. The versions without those terms are reported next to them.

## Predictions

"Gap" means the 95% interval of the odds ratio excludes 1. "No gap" means it includes 1 and its upper end is less than 4 times its lower end; a wider interval that includes 1 counts as inconclusive.

| If the Reactome gap lies in… | Reactome, all evidence | Screens, literature score | Screens, literature-free score |
|---|---|---|---|
| the reference | gap above 1 | no gap | no gap |
| the score | gap above 1 | gap above 1 | no gap |
| neither can be told: the screens themselves favour one group | gap above 1 | any | gap |

- The literature-free score is the control. It is built without papers, so study should not change what it means. A gap there on the screens says the screens detect links of one study group more easily, and then the screens cannot separate the first two rows.
- If Reactome shows no gap on the v11.5 score, the comparison has nothing to explain and is reported as such.
- If the two screens disagree, both are reported and no joint claim is made.
- A screen's "not reported" means not detected, not absent. This lowers every curve but should affect study groups equally once abundance is held; the control row tests that.

## Already looked at

- Which STRING release imported each screen (pair membership only).
- That the v11.5 rule reproduces the published v11.5 combined score (within ±1 for every pair).
- Identifier mapping and file layouts.

No score had been compared with a screen's labels when this file was committed.
