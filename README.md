# When Does Lower Variance Mean Fewer Ranking Reversals in Grouped Cross-Validation?

**Di Wu** · [arXiv:2612.47677](https://arxiv.org/abs/2612.47677) · [Paper (PDF)](https://arxiv.org/pdf/2612.47677) · [Source archive](https://arxiv.org/src/2612.47677v1)

[Verification guide](verification/README.md) · [Figures and source](figures/README.md) · [Data and credits](DATA.md) · [BibTeX](CITATION.bib)

Suppose you can afford 12 fits per classifier. With nine participants, testing every possible group of three would take 84 fits. How should you spend those 12 fits if you want to pick the same winner as the exhaustive comparison?

**In a constructed example, every four-round schedule that minimizes the variance of the score difference reverses the ranking one time in seven. Another schedule at the same cost always agrees with the exhaustive winner.**

<img src="figures/figure-1.png" width="505" alt="Score differences for two schedules with the same mean. The variance minimizer has 12 negative outcomes in 84 placements. The alternative has none.">

*Figure 1. Each bar counts placements of three distinguished participants. The only negative score difference is −5/18 of a percentage point.*

## Reproduce the example

From the repository root, run the following commands with Python 3.10 or newer. Both use only the standard library. They work offline, with no model training or data downloads.

~~~sh
python -I -B verification/verify.py
python -I -B verification/verify_theory.py
~~~

The first command opens with the exact comparison. Variances are in squared percentage points.

~~~text
Constructed 9 balanced mean 325/126 variance 200/147 risk 1/7
Constructed 9 alternative mean 325/126 variance 140975/95256 risk 0
~~~

A successful run of the first program ends with `All requested fixed-table checks passed.` The second program returns JSON with a top-level `"ok": true`. Keep Python assertions enabled.

## What changes across schedules?

Each round tests everyone once, in groups of three. For each test triple, both classifiers train on the remaining participants. A single uniform random assignment of people to positions applies across all rounds. A **strict reversal** occurs when the classifier that wins on average over all possible test triples scores lower under the schedule. Ties count separately.

The data and training rules stay fixed. The probability measures sensitivity to grouping. It does not measure uncertainty about new participants.

| Question | Result | Where to look |
|---|---|---|
| How costly can variance minimization be? | The paper bounds the excess reversal probability over the best schedule. Three rounds without repeated triples can attain the order of the bound. | Theorem 4 and [Figure 2](figures/README.md#figure-2) |
| Would more moments settle the ranking risk? | For any fixed number of moments, two schedules can agree on them for every score table and still have different reversal probabilities on a classification task. | Theorems 6–7 and [Figure 3](figures/README.md#figure-3) |
| Does pair balance also fail on the nine-person activity data? | No. Testing every pair together once minimized both variance and strict reversal risk for all six classifier pairs, allowing ties for the minima. | [Development comparisons](DATA.md) and [Figure 4](figures/README.md#figure-4) |
| Can a small budget guarantee a winner? | With 21 participants and complete rounds of distinct triples, 21 fits per classifier rule out a loss and 28 guarantee a strict win for logistic regression over 5-nearest neighbors. Certifying these minima required all 1,330 splits. | [Conditions and budgets](DATA.md#twenty-one-participants) · Appendix G.6 |

## Recount all 474 nine-person schedule classes

For the full recount, start in a fresh Python 3.12 environment.

~~~sh
python -m pip install numpy==2.5.5
python -I -B verification/verify.py --full
~~~

This checks all 474 four-round schedule classes with distinct triples, all six classifier pairs and all 362,880 participant assignments per class. The [verification guide](verification/README.md) maps each check to the paper and describes optional refitting from the original signals. The programs check finite calculations. The general proofs are in the paper.

The verification files match the ancillary files for [arXiv v1](https://arxiv.org/abs/2612.47677v1) byte for byte. From the repository root, `sha256sum -c SHA256SUMS` checks the archived files and the figure assets on systems with GNU Coreutils.

## Citation

Use the [paper citation](CITATION.bib) or [citation metadata](CITATION.cff). If you use the activity data, please also credit the [original datasets](DATA.md).

## License

The original Python code is available under the [MIT License](LICENSE). The two UCI datasets retain their separate [CC BY 4.0 attribution requirements](DATA.md#reconstruction-and-reuse). The code license does not cover the paper or its figures.
