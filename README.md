# The Cost of Variance Minimization in Repeated K-Fold Cross-Validation

**Di Wu** · [arXiv record](https://arxiv.org/abs/2612.47677) · [Verification guide](repeated-k-fold/verification/README.md) · [Figures](repeated-k-fold/figures/README.md) · [Data and credits](DATA.md) · [Citations](CITATION.bib)

With ten fits per classifier, a lab can run two rounds of five-fold cross-validation. Should it spread each first-round fold evenly across the second round? In the constructed example below, this gives the most precise estimate of the accuracy difference and the **highest chance of choosing the wrong classifier**.

![Two five-fold schedules estimate the same lead. The minimum-variance schedule reverses the ranking in 31.10% of assignments and the minimum-risk schedule in 18.48%.](repeated-k-fold/figures/figure-1.png)

We fix the data, training size and budget. The reference winner is the classifier with the higher mean score over all possible test folds of that size. A single random assignment of participants to a schedule determines the outcome. A reversal is a strict loss for the reference winner. Ties are counted separately.

## Reproduce the comparisons

Use Python 3.10 or later from the repository root, with assertions enabled. These commands use only the standard library. No data download, network access or model fitting is needed.

~~~sh
cd repeated-k-fold/verification
python -I -B verify_folds.py
python -I -B frontier.py
python -I -B verify.py
python -I -B theory/projection.py
python -I -B theory/range.py
python -I -B theory/budget.py
~~~

The [guide](repeated-k-fold/verification/README.md) maps each command to the paper. The optional extended check uses NumPy to replay all 474 classes of nine-person schedules across six classifier pairs and every assignment of participants. It also verifies the multiplicities. The mathematical proofs establish the general guarantees and asymptotic rates.

## Which baseline matters?

The two synthetic ridge examples in Table 1 compare schedules of the same cost within each row. Probabilities are percentages. The independent baseline draws two rounds without rejecting repeated folds.

| Folds | Participants | Fits per classifier | Minimum variance | Independent rounds | Minimum risk among distinct folds |
|---:|---:|---:|---:|---:|---:|
| 5 | 150 | 10 | 31.103 | 30.916 | 18.477 |
| 10 | 600 | 20 | 27.880 | 27.805 | 15.746 |

The excess over the safest schedule exceeds 12 percentage points. The difference from independent rounds is below 0.2 points. Allowing each fixed schedule up to 5% more variance than the minimum still leaves at least 11.93 and 11.49 points of excess risk, respectively, among schedules with distinct test folds.

Table 2 holds the budget at 12 fits per classifier, with four rounds of three folds for nine participants. In this comparison the random baseline rejects the entire schedule if a triple recurs. Pair balance tests every pair together exactly once.

| Task | Random, distinct triples | Pair balance |
|---|---:|---:|
| Constructed nearest-neighbor comparison | 1.0934% | 14.2857% |
| Phone activity data, logistic regression vs. five-nearest neighbors | 7.8358% | 0.9524% |

The phone comparison was chosen after inspecting the results. The examples illustrate different effects of the same design constraint. They do not estimate how often either effect occurs on new tasks.

## Versions and reuse

- **Revised manuscript, January 2027** — [repeated-k-fold](repeated-k-fold/) contains the checks, aggregate score tables and three figures for the title above. Use this directory when reading the revised manuscript, even if the arXiv record still shows the earlier title.
- **Original preprint** — [arXiv:2612.47677v1](https://arxiv.org/abs/2612.47677v1), *When Does Lower Variance Mean Fewer Ranking Reversals in Grouped Cross-Validation?* The original [verification files](verification/README.md) and [four figures](figures/README.md) remain at their original paths. The [first repository snapshot](https://github.com/Smallshoots/ranking-risk-grouped-cv/tree/4e8dfd830837e870886229556b37a3e7ae3cd3c1) retains the original guide.

The two editions share the same aggregate activity scores. Run `sha256sum -c SHA256SUMS` from the repository root with GNU Coreutils to check the listed files.

Original Python code is available under the [MIT License](LICENSE). The UCI source datasets have separate [CC BY 4.0 attribution requirements](DATA.md#reconstruction-and-reuse). The code license does not cover the manuscript or the figures. No raw signals, names or record-level predictions are included.
