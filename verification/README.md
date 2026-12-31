# When Does Lower Variance Mean Fewer Ranking Reversals in Grouped Cross-Validation?

## Start with the supplied scores

Extract the archive and run the following command in the directory containing this file. The checker reads its inputs relative to its own location. It makes no network calls, draws no random samples and trains no models. Use Python 3.10 or newer with assertions enabled. The reference environment used Python 3.12.16.

~~~sh
python -I -B verify.py
~~~

This mode uses the standard library. It checks the archived class summaries, replays the six named nine-person schedules on every assignment, and independently counts the two nine-person randomization laws in Table 2. The final line of a successful run is **All requested fixed-table checks passed.**

For an independent recount of every archived class, use Python 3.12 with NumPy 2.5.5 installed in the active environment.

~~~sh
python -I -B verify.py --full
~~~

The extended mode verifies distinctness of the 474 representatives, computes their labeled weights and matches their sum to the independently counted total of 133,987,980. It then recomputes all six comparisons on each representative over all 362,880 assignments. Scores, ties and reversals are counted from integers. Enumeration is chunked. This mode replaces the smaller six-schedule recount.

## Check the finite identities behind the proofs

~~~sh
python -I -B verify_theory.py
~~~

This second entry point uses the standard library only. It checks the digests of eight arithmetic scripts before running them. A successful run prints a JSON object with **"ok": true**. Preserve line endings when unpacking the ZIP. The projection calculation also checks the digests of two included files. The decision checks use exact arithmetic. A decimal is supplied for display. No new samples or model fits are needed.

| Result | Files | What is checked |
|---|---|---|
| Theorem 4, Figure 2, Appendix C | theory/links.py | Three-round block counts, overlaps and centers for 39,340 schedules on nine positions with a fixed first round and unordered last two, including 28,467 with distinct triples. Checks the local sign laws on six labels, the cumulative generating-function identity at integer cutoffs, and the coordinate arithmetic for the participant types. |
| Appendix C.5 and Proposition 9 | theory/coefficients.py and verify_theory.py | Independent checks of the graph statistics, polynomial identities, the magnitudes of the leading coefficients, the cutoff signs for the eight-round example, the permitted replacement coefficient and normal limits. |
| Appendices B and D.4 | theory/fourth.py and verify_theory.py | On the alternative nine-person design, checks the swap and second-swap identities, the cubic calculation and the exact fourth moment. Checks the algebra of the constants separately. |
| Appendix C.6 | theory/records36.py and theory/finite36.py | Compute 685,440 distance-based predictions by summing the integer training records for each complement and checking their signs. Independently calculate the exact variance slope, both count distributions, all 12 local minima and the uniform lower bound on excess risk. The 36-person task is a finite instance of the synthetic construction. |
| Proposition 5 and Appendix D | theory/concentration.py | Check 27 local endpoint patterns, including noncommuting swaps, the factors 192 and 576, the transition between the two exponents and the range comparison coefficient. Check the variance cap and two size restrictions in Appendix B.6. The functional inequality and its application require the proof. |
| Equation (10) and Appendix G.5 | theory/projection.py | Use activity_21.csv and schedules.json to remove pair contributions, check all 210 constraints and reconstruct the exact variance and the integer guarantee of 213 for pair balance. This calculation needs the complete score table. |
| Appendix G.6 | theory/budget.py | Check the integer bounds, the four admissible nonnegative covers and the witness with scores 5, 1 and -6. A second enumeration checks three rounds without using the compulsory triples. The minimum universal budgets of 21 and 28 fits per learner apply only to this archived comparison and complete rounds without repeated triples. |

The links script also exercises schedules with repetitions and a coordinate table without auxiliary people as arithmetic controls. Theorem 4 assumes distinct triples and a fixed positive auxiliary parameter. The finite checks do not prove uniformity, limits, optimality or the general statements. Those arguments are in the paper.

## Map from the files to the paper

| File | Contents and interpretation |
|---|---|
| constructed_9.csv | Correct counts for the first and second columns of Appendix A, in that order. The historical column suffixes U and V refer to classifiers here. The schedule names in Figure 4 are separate. |
| schedules.json | Schedules for the constructed example, the two eight-round rings at 21 people and the balanced 21-person activity comparison. Positions are zero-based. |
| activity_9.csv | All 84 test triples with 486 records each. Columns after records are correct counts for logistic regression, five-nearest neighbors, one-nearest neighbor and the radial-basis support vector classifier. |
| activity_21.csv | All 1,330 test triples with 324 records each. The supplied columns are correct counts for logistic regression and five-nearest neighbors. |
| classes_9.csv | The 474 four-round classes, keeping twelve distinct triples and preserving round structure. In a round, 048 denotes positions 0, 4 and 8. Slashes separate rounds. Weight counts labeled schedules with unordered rounds. Q is the squared deviation of pair counts from one, summed over position pairs. |
| reference.json | Baseline totals, the integer certificate, variance coefficients, historical simulation summaries and finite ring histograms. |

Each class row gives loss and tie counts for the model named first, over 9! assignments. The first model wins the exhaustive comparison. The prefixes 1 and 5 denote nearest-neighbor classifiers, LR denotes logistic regression and SVM denotes the support vector machine. Rows P and A2 use the schedules in Appendix A.2. Rows C1 and C2 are aligned for Appendix H.3, and U and V give the Figure 4 comparison. All other identifiers are arbitrary.

## Interpretation of the checks

1. **Proposition 1 and Figure 1.** The checker verifies the correct-count formula on all 84 test triples and reconstructs the two histograms. The 84 equal-weight outcomes here are placements of three distinguished people.
2. **Theorems 6 and 7, and Figure 3.** At circle length four, the program checks the interface permutations and the six-record coefficient. It recomputes risks and moments from the stored 16- and 26-record histograms. It does not regenerate these histograms from raw fits. The finite checks cannot establish the arbitrary-order and asymptotic statements in Appendices E and F.
3. **Table 2 and Appendix H.** Each unordered four-round list has six ordered decompositions into two pairs of rounds. Joining compatible pairs gives strict loss counts, ties, moments and deficit statistics. The uniform random comparator conditions on acceptance of the entire schedule. Class means must be weighted by the number of labeled schedules. Counting disagreements between two fixed classes uses one comparison per unordered class pair.
4. **Figure 4.** The script bounds winner error for any choice among empirical maximizers. It verifies the lower difference of 3,544/362,880 and the bounds on expected loss in exhaustive accuracy. These are deterministic bounds. The two schedules were selected after inspecting the development table. Their behavior does not estimate the frequency of such effects on other data.
5. **Appendices B, G and I.** The integer certificate uses all 1,330 triple scores and proves a lead of at least 116 correct predictions for any set of 70 distinct triples with ten appearances per person. The separate bound of 213 applies when each pair meets once. The 50,000 accepted schedules and their average Q are historical quantities. The checker uses the saved average for the plug-in variance and uses counting bounds for the deterministic interval. No simulation is repeated. The program also checks the repeated-triple example and both size calculations for the stated normal bound. With the displayed constant of 96 the radius saturates for $n\le1536$ if $0<\mu\le\sigma$. The two-interval comparison with positive variances requires $n>24{,}576$.

6. **Theorem 2 and Proposition 9.** The checker verifies the rounded constant and size thresholds, the sums of squared pair counts 416 and 168 and the coefficient 31/52. The asymptotic rates and the general budget result require mathematical proofs. Appendix B gives the operator proof. Appendix F.5 turns the two block counts into a formula for any permitted replacement fraction.
7. **Appendix H.3.** The program checks the four-slot pattern by its two disjoint components. This algebraic example uses a synthetic table on C1 and C2. The activity loss counts are separate.
8. **Appendix H.5.** Two exact calculations check the covariance ordering. The first uses integer overlap sums and the second uses the six unrounded scalar variance differences. The three leading minors apply to the integer matrix before multiplying by its positive factor.

## Optional reconstruction from the original signals

The packaged files suffice for all verification commands above. A separate script can check those tables starting with the original UCI ZIP files. This path trains models. Use a fresh Python 3.12 environment and the pinned packages. Supply only the option for each archive that is available.

~~~sh
python -m pip install -r requirements.txt
python -I -B refit.py --help
python -I -B refit.py --uci344 /path/to/original-344.zip
python -I -B refit.py --uci240 /path/to/original-240.zip
~~~

The nine-person path checks 336 fits. The 21-person path checks 2,660 fits for the two published columns using only training members of the archive. The historical study trained four models on both data sets. Appendix G.1 lists preprocessing, software, the fitting seed 20261227 and the original cost. The script restricts computation to one thread and checks archive digests before reading the data. Repackaged files may have different digests. Platform and library differences can affect predictions near a tie. In preparing this revision, the optional script was checked for imports and command-line parsing only. The fixed-table modes above were both run.

The data files are derived aggregate counts. The original signals, participant names and record-level predictions are excluded. Sources and expected SHA-256 digests of the original downloads follow.

- [Blunck et al., Heterogeneity Activity Recognition, UCI 344](https://doi.org/10.24432/C5689X)  
  `8c9f8dd5f50074feaad2c5cec5d927a4fc8366324de26079629a3de3aef0e124`
- [Reyes-Ortiz et al., Human Activity Recognition Using Smartphones, UCI 240](https://doi.org/10.24432/C54S4K)  
  `c00b803081a5c797cd5e4b83700a9810b38d53d9d84e01917e090e1fdbc81031`

The nine-person 5-NN versus 1-NN comparison and the 21-person LR versus 5-NN comparison were originally specified. The nine-person LR versus 5-NN comparison was highlighted after inspecting its outcomes. All risks in the paper condition on the data and fitting rules.
