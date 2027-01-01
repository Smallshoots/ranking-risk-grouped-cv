# The Cost of Variance Minimization in Repeated K-Fold Cross-Validation

## Finite comparisons and data checks

Unpack the whole archive, keep its directory structure and run these commands from the directory containing this file. Python 3.10 or later with assertions enabled suffices. The reference environment uses Python 3.12.16. These six commands use the standard library. They require no network connection, language model, external data or random samples.

~~~sh
python -I -B verify_folds.py
python -I -B frontier.py
python -I -B verify.py
python -I -B theory/projection.py
python -I -B theory/range.py
python -I -B theory/budget.py
~~~

| Entry point | Where to look in the paper | Evidence |
|---|---|---|
| verify_folds.py | Figure 1, Table 1, Appendices A and H.6 | Reconstructs both learners' choices for the six three-mark cases. For the ridge tasks it groups all test sets by the counts of marked, additional, distinguished and ordinary participants. It determines both fitted signs from training complements, then counts the outcomes of two rounds using intersection sizes. Also checks the independent-round baseline, the relative variance allowance, 651 deterministic block constructions, the normal illustration and the parity constraints for the long cycle. |
| frontier.py | Table 2, Appendix I | Uses no input files. Counts the nine-person synthetic reversals and deficits above half a percentage point, the variance and the minimum risk as the variance allowance increases. |
| verify.py | Table 2, Appendices I–K | Recomputes the nine-person artificial example, two randomization laws, changes of winner under different tie rules, the 21-person integer bound, overlap variances and Cantelli bounds. Reconstructs the synthetic variance trade-off from all 474 archived classes, checks the activity results and replays four named schedules on every assignment. |
| theory/range.py | Section 4, Appendix J.3 | Certifies the three minimum residual ranges by exhibiting additive adjustments and equal-exposure pairs of triples. Checks the bounds from Eq. (6) exactly before rounding. |
| theory/projection.py | Appendix J.5 | Removes the pair component, checks the 210 constraints and reconstructs the balanced variance and the guaranteed lead of 213 correct predictions. |
| theory/budget.py | Appendix J.6 | Verifies the smaller integer certificate, four covers and the three-round witness. Also enumerates the nonleading three-round schedules directly. |

The first command reports excess probabilities of 12.625210 and 12.134554 percentage points for completely distinct folds at five and ten folds, respectively. Under the additional half-fold cap they are 2.937973 and 3.097289 points. Relative to two independent rounds that allow repeats, the minimum-variance schedules have 0.186153 and 0.074991 percentage points of excess risk. Allowing variance up to 105% of its minimum still leaves lower bounds of 11.9328 and 11.4996 points relative to the best distinct-fold schedule. These tasks have different data and budgets. Figures 2 and 3 are schematic. The classifier calculations, counts and finite schedules use integers or rational numbers, with decimal conversion for display. The illustrative normal tails use the standard library complementary error function. General optimality, the uniform approximation and the asymptotic rates require the proofs in the paper.

## Checking one claim

- For the nine-person synthetic comparison, run `python -I -B frontier.py`. The five improvements in the best reversal count out of 84 occur at Q = 0, 8, 12, 14 and 16. A 5% relative variance allowance permits a minimum of one reversal in 84. The first zero requires a fraction 35/648 above minimum variance. The allowance applies to each fixed schedule. Independently, `verify.py` checks S124 and S071 against the archived representatives.
- The random distinct-fold design yields 1,464,960 synthetic reversals in 133,987,980 schedules, including 798,660 losses by more than half a percentage point. This differs from drawing unrestricted independent rounds in Table 1.

- For the two minimum budgets, run `python -I -B theory/budget.py` from the unpacked directory. It verifies the input digest, the sum of positive residuals, all 40 candidate triples, all four possible nonnegative covers, their six pairwise conflicts and the three witness sums 5, 6 and 0. The sign of z is reversed relative to the LR lead in Table 2.
- For the two aggregate score tables, variance comparisons and four-way example, run `python -I -B verify.py`. The optional full replay below checks every archived schedule representative.
- For the exact residual ranges, run `python -I -B theory/range.py`. Its coefficients are in count units. A pair of matching lower and upper bounds replaces the need to run an optimization solver.

## Data files

| File | Contents |
|---|---|
| theory/candidates_21.csv | The 40 triples retained in Appendix J.6, with z = correct(5-NN) minus correct(LR) and integer residual e. The budget check rebuilds this list from all 1,330 rows before checking the four exact covers. |
| constructed_9.csv | Correct counts for the two nearest-neighbor classifiers in Appendix I. The U and V suffixes here identify classifiers. |
| activity_9.csv | All 84 triples. Each has 486 records. The correct-count columns are logistic regression, five-nearest neighbors, one-nearest neighbor and the radial-basis support vector classifier. |
| activity_21.csv | All 1,330 triples. Each has 324 records. The columns are logistic regression and five-nearest neighbors. |
| classes_9.csv | All 474 equivalence classes of four complete rounds with distinct triples. Each row records a representative, its weight, its overlap statistic Q and the loss and tie counts over 9! assignments for each pair. |
| schedules.json | Zero-based schedules used for the constructed example and the 21-person balanced comparison. |
| reference.json | Archived counts, certificates, variance terms and numerical summaries needed for comparison. |

In the two activity files, i, j, k are zero-based participant indices in the order given in Appendix J.1. The records column gives the common denominator for that triple. The count table for each dataset is complete. The range certificates use the unmodified CSV files, including their line endings.

In the class file 048 means positions 0, 4 and 8. Slashes separate rounds. The weight counts labeled schedules with unordered rounds. P and A2 correspond to the two schedules in Appendix I.2. U and V refer to the schedules compared in Appendix K.4. Here these letters label schedules. The name before a hyphen in a score comparison identifies the exhaustive winner. The prefixes 1 and 5 identify nearest-neighbor classifiers. LR denotes logistic regression and SVM denotes a support vector machine.

The comparator in Table 2 draws independent rounds and rejects the entire schedule on any repeated test fold. The exact nine-person counts come from joining pairs of compatible rounds and correcting for the number of decompositions. At 21 participants the observed average Q over 50,000 accepted draws is historical. The check uses that average for the reported estimate and independently verifies analytic bounds on the true variance. The integer guarantees are deterministic. Auditing every split is a separate expense from running one schedule.

Appendix I gives the synthetic nine-person task. We computed the activity counts from the two UCI datasets credited below, using the preprocessing and fitting rules in Appendix J.1. Appendix K describes the enumeration of the nine-person schedule classes. We selected the phone comparison of logistic regression and five-nearest neighbors after inspecting the results. The comparison of the two nearest-neighbor rules and the 21-person comparison were specified in advance. No result here estimates how often these effects occur in new data.

## Optional extended checks

To check class coverage, multiplicities and the archived counts by enumerating all assignments for every representative, use Python 3.12 and NumPy 2.5.5. This takes longer than the standard-library check and replaces the four-schedule replay.

~~~sh
python -I -B verify.py --full
~~~

To reconstruct predictions from the original signals, install the pinned dependencies in a fresh Python 3.12 environment and provide the local UCI archives. This optional path fits models. The files above already suffice to verify the finite comparisons.

~~~sh
python -m pip install -r requirements.txt
python -I -B refit.py --help
python -I -B refit.py --uci344 /path/to/original-344.zip
python -I -B refit.py --uci240 /path/to/original-240.zip
~~~

The nine-person path checks 336 fits. The 21-person path checks 2,660 fits for the two included columns using the original training partition. Appendix J.1 lists the preprocessing, fitting seed 20261227, software and original cost. The script uses one thread and checks archive digests. Repackaging can change a digest. Platform differences may affect predictions near ties.

## Data attribution

The files contain aggregate counts. Raw signals, participant names and record-level predictions are excluded. The two source datasets are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The counts are derived through preprocessing, fitting and scoring as described in Appendix J. Original downloads and SHA-256 digests follow.

- [Blunck et al., Heterogeneity Activity Recognition, UCI 344](https://doi.org/10.24432/C5689X)

  8c9f8dd5f50074feaad2c5cec5d927a4fc8366324de26079629a3de3aef0e124
- [Reyes-Ortiz et al., Human Activity Recognition Using Smartphones, UCI 240](https://doi.org/10.24432/C54S4K)

  c00b803081a5c797cd5e4b83700a9810b38d53d9d84e01917e090e1fdbc81031
