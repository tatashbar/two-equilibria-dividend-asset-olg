# Programs for "Two Equilibria at One Asset Price in an Overlapping-Generations Economy with Capital and a Dividend-Paying Asset"

Python 3.11 with the package mpmath (version 1.3). Each program runs from any folder in isolated mode
(`python3 -I code/<name>.py`, or the full path to the program) and writes its printed output to `results/`.
No data are read. Random draws use a fixed seed, so every run gives the same output. Run times are wall times
of one run on a desktop computer.

Lemmas, theorems, propositions and tables are those of the paper.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `certify_example.py` | 1 to 4 min | `results/certify_example.out` | computer-assisted proof of Theorem 3: on 300 subintervals of initial prices in [0.5874, 0.5877], outward-rounded interval arithmetic (mpmath.iv, 40 digits) encloses both date-1 roots, excludes the smaller root at every later date before the tail by a cutoff, encloses the path, checks positive prices and positive net investment, and checks hypotheses (a)-(c) of Lemma 4 at the entry date; prints the intervals for k_1, the initial bubble shares, the date-1 returns, the enclosures of Table 2 and the threshold R* of Theorem 1 (a computed value). Ends with `RESULT: PASS` |
| `check_analytic.py` | 2 to 3 min | `results/check_analytic.out` | tests, not proofs, in 50-digit arithmetic on random parameter draws: convexity in Lemma 2 (and nonconvex points outside its condition), Theorem 1 (no violation at roots with H_x <= m G and nonnegative net investment), the construction of Proposition 1, Proposition 2 |
| `describe_example.py` | 20 s | `results/describe_example.out` | floating-point computation of Table 1 (all equilibria at k_0 = 0.078 by initial price; the prices P_L, P_C, p_f) and the coordinates of Figure 2 |
| `illustrate_theorem2.py` | 20 s | `results/illustrate_theorem2.out` | the construction in the proof of Theorem 2 for a full-depreciation economy (alpha = 0.3): k_a, p_f, k_0*, and both equilibrium paths for 400 periods (computed) |

## Notes

- In `certify_example.py` floating point is used only to propose brackets and cutoffs; every inequality used in
  the proof is then checked with intervals, and a comparison passes only if it holds for the whole interval.
- The monotonicity argument that reduces hypothesis (b) of Lemma 4 to one inequality, and the concavity that
  reduces (c) to two endpoint checks, are proved in the text (proof of Theorem 3).
- Table 1 and Figure 2 are computed values in double precision; they are not part of any proof.
