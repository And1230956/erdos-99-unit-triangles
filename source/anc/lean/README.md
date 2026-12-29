# Kernel checks for the finite comparisons

These files formalize **finite arithmetic statements**. They use Lean's Init library and closed reductions by `decide`. They require neither Mathlib nor a project build. The theorem on the exchanges depends on no axioms, as do the four final comparisons. There is no use of native evaluation as a proof rule.

This is not a formalization of Erdős problem 99. The correspondence between the arithmetic and Euclidean geometry is explained below and in §13. No Lean result here establishes the free replacement lemmas, the continuous face inequality, the bounds on the terminal coefficients, or the compactness and comparison arguments.

## Replay

We used Lean 4.14.0 on Linux x86-64. From this directory run

```sh
python3 compare.py
lean -j1 -s65536 -T0 -M6800 Exchanges.lean
lean Margins.lean
```

The first command compares the literal rows, their order, interval endpoints, widths, rival bounds and ordered lists of signed coordinates against [the original data](../check/free-edits.json). It does not inspect compiled Lean artifacts. The two Lean files are independent. The larger one can take several minutes. We used one worker, a 64 MiB stack, no heartbeat budget and a 6800 MB memory budget. The input is fixed and all loops are over finite ranges. See [the execution record](record.txt).

## Exchanges.lean

The statement `BoundaryEdits.verified` gives the number of rows and sites, `tilesFrom 0 certificate = true`, and `checks r = true` for every row of that list. The recursion in `tilesFrom` matches consecutive ends, stops at 17321, and tests the square comparison for the last slope to reach at least 1/√3. The widths and intervals are positive. The list has 23 entries and 239 coordinate pairs.

Use S = 10⁸ for coordinates and M = 30000 for slope indices. The integer expression `height` encodes the unnormalized height for slope k/M in units of 1/(MS). In `lowest` the initial value 20MS exceeds all relevant heights since every input site has norm less than 9S and 0 ≤ k ≤ 17321 < M. Equal-parity integers u,w give the scaled offsets (p,q√3) = (Su/2, Sw√3/2). Then

* `positive x y` tests x + y√3 > 0. The squaring branches separate the possible signs.
* `near` tests whether the distance from a scaled site (x,y) to the offset is strictly less than S. Its surd has coefficients S² − (x−p)² − y² − 3q² and 2yq.
* `fits` includes enough offsets for every strict test. Nearness forces |u| < 2(|x|+S)/S and |w| < 6(|y|+S)/(5S), since √3/2 > 5/6. The upper bounds are at most maxU+1 and maxW+1, respectively. Differences need testing in only one order for these rectangular bounds. The reverse order has the same coordinate magnitudes and the zero difference also fits. The rival count uses both orders.
* `separated` checks intrapattern distances and size bounds. `old` and `rival` count the two finite sets of offsets defined in §13. The former count is strictly smaller than the pattern size. The latter is at most j, with one representative per sign pair. The last integer square comparison is the lower bound 0.0211 on the guaranteed gain. See also [the Python version](../check/free-check.py).

## Margins.lean

The assumptions translated into these comparisons include the lower terminal coefficients 0.21701705 and 0.21617481, the factor 1.010, the free gain 0.0211, the identity cos²(π/12) = (1+b)/2 with b = √3/2, and π < 22/7. The file checks rational consequences using units of 10⁻⁸. Its constants G, g, L and F correspond to 0.2067, 0.2063, 0.2148 and 0.412. Here F denotes the bound on the cost, not the entire function.

* `terminal` brackets b by squaring. It checks the two terminal threshold comparisons, the free upper bound, the two strict margins and the data d and H used in the disk lemma.
* `slopes` checks the intercept signs on the last two radial intervals and their total increment.
* `disk` bounds the three endpoint norms in §15 with π replaced by 22/7. Denominators 7 and 96·7 are cleared before squaring.
* `strictGap` checks the remaining scalar bounds, including (0.2148 − (b/2 − 1/4))² > 0.00101 with the sign checked before the natural-number subtraction.

The optional [additional checks](../check/audit) also contain an independent version of many of these arithmetic comparisons.

