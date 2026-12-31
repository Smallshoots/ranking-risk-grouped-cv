# Activity data, development comparisons and attribution

[Project overview](README.md) · [Verification guide and archive hashes](verification/README.md) · [Reconstruction code](verification/refit.py)

The two activity tables contain aggregate correct counts. In each row, `i`, `j` and `k` are zero-based indices for the three held-out participants. Each classifier trains on the remaining participants. The `records` column gives the denominator for every classifier in the row. Raw signals, names and record-level predictions are excluded.

| File | Participants | Test triples | Records per triple | Classifiers |
|---|---:|---:|---:|---|
| [activity_9.csv](verification/activity_9.csv) | 9 | 84 | 486 | Logistic regression, 5-nearest neighbors, 1-nearest neighbor, support vector machine |
| [activity_21.csv](verification/activity_21.csv) | 21 | 1,330 | 324 | Logistic regression, 5-nearest neighbors |

The [constructed example](verification/constructed_9.csv) comes from Appendix A. It is independent of both activity datasets.

## Nine participants

**Source.** H. Blunck, S. Bhattacharya, T. Prentow, M. B. Kjærgaard and A. Dey (2015). [Heterogeneity Activity Recognition](https://archive.ics.uci.edu/dataset/344/hhar). UCI Machine Learning Repository. [DOI 10.24432/C5689X](https://doi.org/10.24432/C5689X).

**Processing.** We used the phone accelerometer from `s3_2` and formed nonoverlapping windows of 512 samples within uninterrupted segments. Selecting 27 windows per activity for each of six activities gave 162 records per participant.

**Interpretation.** Random rounds were drawn independently and the whole schedule was rejected if a triple repeated. In the balanced design every pair was tested together once. The table reports strict reversal probabilities from exact counts over four rounds. Ties are counted separately.

| Exhaustive winner vs. challenger | Random rounds, distinct triples | Pair balance | Selection |
|---|---:|---:|---|
| 5-nearest neighbors vs. 1-nearest neighbor | 0.0351% | 0% | Original comparison |
| Logistic regression vs. 5-nearest neighbors | 7.8358% | 0.9524% | Highlighted after examining the results |

The probabilities are displayed to four decimal places. The [474 schedule classes](verification/classes_9.csv) have different numbers of labeled schedules. The `weight` column accounts for this when reconstructing the random design. [Figure 4](figures/README.md#figure-4) also uses a comparison chosen after examining the development data.

**Dataset paper.** A. Stisen et al. (2015). [Smart Devices are Different: Assessing and Mitigating Mobile Sensing Heterogeneities for Activity Recognition](https://doi.org/10.1145/2809695.2809718). SenSys.

## Twenty-one participants

**Source.** J. Reyes-Ortiz, D. Anguita, A. Ghio, L. Oneto and X. Parra (2013). [Human Activity Recognition Using Smartphones](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones). UCI Machine Learning Repository. [DOI 10.24432/C54S4K](https://doi.org/10.24432/C54S4K).

**Processing.** We used only the original training partition. For each participant we kept every other 128-sample window starting with the first, then selected 18 windows per activity from the three total-acceleration channels. This gave 108 records per participant.

**Interpretation.** The original comparison was logistic regression against 5-nearest neighbors. For complete rounds with distinct test triples, the [integer certificate](verification/theory/budget.py) gives two exact minimum budgets on this fixed table.

| Fits per classifier | Complete rounds | What every such schedule guarantees |
|---:|---:|---|
| 21 | 3 | Logistic regression cannot lose. A tie is possible. |
| 28 | 4 | Logistic regression wins by at least eight correct predictions. |

The audit used all 1,330 test triples. The 21 and 28 fits measure the cost of running a schedule covered by the guarantee. Establishing it required the full archive.

**Dataset paper.** D. Anguita et al. (2013). [A Public Domain Dataset for Human Activity Recognition Using Smartphones](https://www.esann.org/sites/default/files/proceedings/legacy/es2013-84.pdf). ESANN.

## Reconstruction and reuse

Both CSV files were derived from the original signals by computing 39 features per window, fitting the scaler on training participants, training classifiers and aggregating correct predictions. The fitting seed was `20261227`. Appendix G.1 specifies the preprocessing and models. The [optional refit instructions](verification/README.md#optional-reconstruction-from-the-original-signals) list the original ZIP digests and pinned dependencies.

Both UCI datasets are distributed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Retain the dataset credits and indicate any further changes when reusing these results. This statement concerns the source data.
