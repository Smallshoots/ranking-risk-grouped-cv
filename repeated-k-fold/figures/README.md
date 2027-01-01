# Figures for the January 2027 revision

[Project overview](../../README.md) · [Verification guide](../verification/README.md)

## 1. The same lead, different winners

![Five-fold comparison with 10 fits per classifier](figure-1.png)

The rows have the same mean lead of 1.96 accuracy points. The minimum-variance design makes large defeats rarer and narrow defeats more frequent. The [source](fig-opening.tex) includes the article caption. [The fold check](../verification/verify_folds.py) computes the probabilities using rational arithmetic.

## 2. When the two events coincide

![Two overlaps between events of the same individual probability](figure-2.png)

When a trigger in either round is sufficient to reverse the ranking, the reversal probability is the size of the union. More overlap between the events reduces that probability. The lengths are schematic. [Source](fig-events.tex).

## 3. How relative lead changes the guarantee

![The excess risk can stay positive at a lead of order one over K and shrinks at larger leads](figure-3.png)

The horizontal axis increases with the lower bound on the exhaustive lead divided by the score range. The solid curve represents matching upper and lower orders. The dashed part shows an upper bound. The figure is schematic. [Source](fig-scale.tex).

## Render the figures

Run the following from this directory with pdfLaTeX, TikZ and Poppler installed.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error plots.tex
pdftoppm -r 300 -png plots.pdf figure
~~~

[The wrapper](plots.tex) uses the three manuscript inputs unchanged and omits the captions in the rendered images. The reference build used TeX Live 2025. Rendering and font versions can affect the image bytes.
