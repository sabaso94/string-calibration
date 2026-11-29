# STRING score calibration audit

The audit checks whether STRING confidence scores mean what they say: whether links scored 0.7 turn out true about 70% of the time against reference sets, overall and across groups of proteins.

## Scores

**Published score**:
The combined score as it appears in STRING's download files.
_Avoid_: STRING score (ambiguous), raw score

**Recomputed score**:
The combined score rebuilt from the per-channel scores using STRING's combination rule. It is the baseline that every modified score is compared against.

**Score without database evidence**:
The recomputed score with the database channel's direct and transferred evidence set to zero.
_Avoid_: corrected score, clean score

**Channel**:
One kind of evidence behind a STRING link, such as text mining, experiments, coexpression or database.
_Avoid_: evidence type (in figures), subscore

**Below-150 group**:
Eligible pairs that STRING does not list, or whose score falls below 150 after a modification. They are graded together as one group because the files leave out scores under 150.
_Avoid_: unscored pairs, missing pairs

## References

**Reference**:
A curated set of pathways, terms or complexes used to decide whether a pair is truly linked.
_Avoid_: gold standard (except when quoting STRING), ground truth

**Eligible pair**:
A pair of proteins that both appear in the reference being used. The set of eligible pairs is fixed once per reference, before any score is modified.

**True pair**:
An eligible pair that shares at least one pathway, term or complex in the reference.

**Unsupported pair**:
An eligible pair that shares nothing in the reference. It is counted as false, knowing that the reference is incomplete.
_Avoid_: negative, false pair (in prose)

**Independent reference**:
A reference that STRING neither imports nor fits its scores on.

**Held-out reference**:
A reference that STRING imports but does not fit its scores on. It is graded against the score without database evidence.

**In-sample reference**:
A reference that STRING fits its scores on: KEGG for functional links, yeast Complex Portal for physical links. It is graded against the score without database evidence.

## Study bias

**Focused publication count**:
The number of papers that mention a gene and at most 100 genes of its organism. It measures how much a protein has been studied in its own right.
_Avoid_: citation count, popularity

**Study group**:
One of three groups of proteins within an organism by focused publication count: little-studied (bottom 25%), typical (middle 50%) and well-studied (top 25%). A pair belongs to the study group of its less-studied protein.
_Avoid_: dark proteins (except in prose), tier

**Annotation depth**:
The number of pathways, terms or complexes a protein belongs to in a given reference.
_Avoid_: coverage

## Calibration

**Reliability curve**:
The share of true pairs plotted against the average STRING score, bin by bin, for one reference and one group of pairs.
_Avoid_: calibration plot, reliability diagram (in figures)

**Same-score odds ratio**:
How much more or less often pairs in one group are confirmed by the reference than pairs in a comparison group with the same STRING score. A value of 1 means the score is equally calibrated in both groups.
_Avoid_: bias factor, calibration gap (as a number)
