# Two Equilibria at One Asset Price in an Overlapping-Generations Economy with Capital and a Dividend-Paying Asset

Tohid Atashbar. Version 1.2, 18 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25305697 (all versions). Version 1.2: https://doi.org/10.5281/zenodo.25392722 . Version 1.1: https://doi.org/10.5281/zenodo.25391904 . Version 1.0: https://doi.org/10.5281/zenodo.25305698

## What this is

A paper (`paper/two_equilibria_dividend_asset.pdf`, with its LaTeX source), the programs behind its
computer-assisted proof, tests and computed tables (`code/`), and their saved outputs (`results/`).

## Summary

In Tirole's (1985) overlapping-generations economy with capital and a dividend-paying asset, the
characterization by Pham and Toda assumes that saving rises with the interest rate; each equilibrium is then
determined by its initial asset price. The paper studies the case in which the old are more risk averse than
with log utility (relative risk aversion g > 1), so that saving falls with the interest rate. Production is
Cobb-Douglas, utility is isoelastic, dividends are deterministic.

- **Reduction and shape.** Equilibrium reduces to H(k_{t+1}, p_t) = W(k_t) and p_{t+1} = r(k_{t+1}) p_t -
  d_{t+1}. When the curvature of utility in youth satisfies sigma <= 1 + alpha (g - 1), H is strictly convex in
  next period's capital, so there are at most two continuations from given capital and asset price.
- **When the price pins down the path.** A sharp inequality on the gross return to capital rules out a fold at
  any root with nonnegative net investment. A cap on the return that violates it at every date gives at most
  one equilibrium per initial price among such paths.
- **Two equilibria at one price (general).** For every economy with g > 1, the curvature condition and capital
  over-accumulated without the asset, there are geometrically vanishing dividends, an initial price and an
  initial capital stock with exactly two equilibria; both have positive bubbles, vanishing prices and capital
  converging to the no-asset steady state. The construction needs a large fall of capital in the first period.
- **Example with positive investment.** With alpha = 0.12, delta = 0.4, log utility when young and g = 2,
  there are exactly two equilibria for every initial price in [0.5874, 0.5877] at initial capital 0.078, with
  initial bubble shares in [0.0762, 0.1113] and [0.0093, 0.0522]. The proof uses interval arithmetic for the
  first periods and an analytic lemma after that.

Limits. All results are deterministic; uncertain dividends, longer lives and sunspots are not studied. The
example is constructed, not calibrated, and is proved on one interval of initial prices; the description of all
its equilibria (a continuum of prices with two branches, a bubbleless equilibrium inside the interval and an
asymptotically bubbly one at the lowest price) is computed, not proved. The general construction requires
chosen dividends, initial price and initial capital.

Earlier work. Pham and Toda (Econometrica 2026, and arXiv:2501.16560) characterize all equilibria of this
economy under monotone saving and correct Tirole's Proposition 1(c); this paper treats the case their
monotone-saving assumption excludes. That several equilibrium paths can start from the same initial conditions
when saving falls with the interest rate is known for the Diamond economy without an asset (Michel and de la
Croix, Economics Letters 2000; Pham and Pham, arXiv:2510.14418, Section 3.2; the uniqueness of this equilibrium
is the subject of de la Croix and Michel 2002, Section 1.5.2). For an exchange economy with a dividend-paying
asset it has been noted that the return that follows a given initial asset value need not be unique (Bosi, Le
Van and Pham, HAL working paper hal-05199274, version 4, and arXiv:2508.03230, Section 3.2). Their Remark 2 and
Corollary 5 (online appendix) give a continuum of equilibria, with and without bubbles, when c v'(c), with v the
utility from consumption in old age, need not be increasing, so that saving may fall with the interest rate; the
equilibria of that continuum start from different initial asset values. What this paper adds is limited to Tirole's economy
with capital and a dividend-paying asset, where two equilibria can share the same capital stock and the same
initial asset price.

## How to run

Python 3.11 with mpmath (`requirements.txt`). From any folder:

    python3 -I code/certify_example.py
    python3 -I code/check_analytic.py
    python3 -I code/describe_example.py
    python3 -I code/illustrate_theorem2.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) Each writes its output to
`results/`. Together they take about ten minutes. `code/README.md` gives the output files, the run times and
the statements each program supports. To rebuild the paper: `pdflatex two_equilibria_dividend_asset.tex`,
three times, in `paper/`; the figures are drawn in the source with TikZ/pgfplots, and the reference list is
written out in the source.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance.
The author chose the problem, directed the work at each stage, decided which results to pursue and set the
standards of verification. Under that direction the AI systems were used to derive and check the proofs, to write the
programs, to run the computations and to draft the text. The author has read the statements of the results and
followed the overall structure of the proofs, but has not checked every argument line by line. The
line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments
separately and corrected them where needed. The author is responsible for the content and for any errors. The
results have not yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Changes in version 1.2

Version 1.2 changes no result. The account of earlier work adds that Remark 2 and Corollary 5 of Bosi, Le Van
and Pham (HAL working paper hal-05199274, version 4, 12 December 2026) give a continuum of equilibria, with and
without bubbles and with different initial asset values, when c v'(c) need not be increasing, so that saving may
fall with the interest rate. The reference to that paper now cites its HAL version, with the arXiv number.

## Changes in version 1.1

Version 1.1 changes no result. The introduction of the paper now says that several equilibrium paths from the
same initial conditions, when saving falls with the interest rate, are known from earlier work: Michel and de
la Croix (2000) and Pham and Pham (2025, Section 3.2) for the Diamond economy without an asset (with de la Croix
and Michel, 2002, Section 1.5.2, on its uniqueness), and Bosi, Le Van and Pham (2025), who note for an exchange
economy with a dividend-paying asset that the return that follows a given initial asset value need not be
unique. It states that what the paper adds is limited to Tirole's economy with capital and a
dividend-paying asset, where two equilibria can share the same capital stock and the same initial asset price,
and it thanks Ngoc-Sang Pham for pointing to earlier work on this point. The sentence of this file on the closest earlier work
is replaced by the paragraph "Earlier work" above. The first sentence of "How this work was carried out" now
names Economic Modeling Studio.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Two Equilibria at One Asset Price in an Overlapping-Generations Economy with Capital and a Dividend-Paying Asset.* Version 1.2, 18 December 2026. https://doi.org/10.5281/zenodo.25305697 (all versions); https://github.com/tatashbar/two-equilibria-dividend-asset-olg.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
