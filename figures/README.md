# Figures from the paper

[Back to the project](../README.md) · [Guide to the checks](../verification/README.md)

The first three figures use constructed examples. The fourth uses archived activity-recognition scores. Each source file retains its original caption and figure label.

## Figure 1

**The same mean, different chances of a reversal** · [TikZ source](fig-gap.tex)

<img src="figure-1.png" width="525" alt="Two distributions with identical means. Twelve placements cross below zero for the balanced schedule. None cross below zero for the alternative.">

The vertical bars count the 84 equally likely ways to place three distinguished participants in nine positions. Each schedule uses four rounds and 12 fits per classifier. A narrow distribution can still put more mass below zero. On this constructed task the variance minimizer reverses the ranking in 12 of the 84 placements.

[Correct counts](../verification/constructed_9.csv) · [Schedules](../verification/schedules.json) · [Proposition 1 check](../verification/verify.py)

## Figure 2

**What one participant sees over three rounds** · [TikZ source](fig-links.tex)

<img src="figure-2.png" width="525" alt="Three edges form a triangle among the partners of participant p. Two additional people complete another group.">

Each edge joins the two people tested with participant *p* in one round. A triangle means each of *a*, *b* and *c* meets *p* twice. When *p*, *b* and *c* are tested together, *a* needs two partners outside that group. The proof of Theorem 4 uses these local restrictions to compare schedules.

[Block and overlap calculations](../verification/theory/links.py)

## Figure 3

**Two ways to join the same pairs** · [TikZ source](fig-ring.tex)

<img src="figure-3.png" width="500" alt="For one hub, swapping the top matching turns two four-cycles into a single eight-cycle.">

Add one common participant, the hub, to each solid edge to obtain a test triple. A second hub takes the unused matching at each interface. Switching the matching at the top changes how the triples connect while preserving every pair count. The diagram illustrates the length-four construction in Theorem 6.

[Schedules](../verification/schedules.json) · [Stored histograms](../verification/reference.json)

## Figure 4

**Lower variance for every classifier pair can still mean more errors at the top** · [TikZ source](fig-choice.tex)

![All six pairwise score differences have lower variance under U than under V, while U misses the exhaustive winner more often.](figure-4.png)

On the nine-person activity table, the support vector machine wins the exhaustive comparison. Moving from schedule *V* to *U* increases the probability of missing that winner by at least 3,544/362,880 (about 0.9766 percentage points), regardless of how ties for first place are broken. The brackets give deterministic bounds over tie rules. The increase in expected loss of exhaustive accuracy is only 0.0204 to 0.0253 percentage points.

The two schedules were selected after inspecting these scores. The pair-balanced schedule always picks the exhaustive winner on this table.

[Activity scores](../verification/activity_9.csv) · [Schedule classes](../verification/classes_9.csv) · [Selection details](../DATA.md)

## Render the figures

The PNG files are ready to view. To rebuild them, copy the five `.tex` files to an empty directory. Run these commands there with pdfLaTeX, the Times fonts, TikZ and Poppler's `pdftoppm` available.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error plots.tex
pdftoppm -r 280 -png plots.pdf figure
~~~

[plots.tex](plots.tex) typesets one figure per page. It hides the captions in the images and leaves the original sources intact. Font and rendering versions can change the PNG bytes.
