# Reproducing the two finite estimates

Run the commands below inside this directory. Use a POSIX shell, Python 3.10 or newer with assertions enabled, and a C++20 compiler with signed 128-bit integers. The local reference run used CPython 3.12.14 and GCC 14.2.0 on x86-64 Linux. No third-party Python packages, external data, model calls or special instruction sets are required. The working directory must be writable.

```sh
sh verify.sh 4
```

The optional argument sets the number of independent workers for the final box check. The default is one. It writes regenerated.json, parameters.hpp, tables.hpp and the executable check. The last line of a successful run is `All 8318 boxes certified.` Inspect the exit code as well. The main outputs are recorded in [verification.txt](verification.txt), including a full run with GCC’s UndefinedBehaviorSanitizer and standard-library assertions. To reproduce that run, save the two-line wrapper shown there in an executable file and set the CXX environment variable to its absolute path.

## Orientation cost

The mathematical specifications are in §6 and Appendices A–B of the paper.

* `data.json` supplies integer parameters. `constants.py` and `symmetry.py` check the fixed-point constants, elementary series tails, and the two calibrations on their respective axes.
* `derivative.py` computes the pure eighth-derivative majorants using integer bounds. The runner compares the result byte for byte to `bounds.json` and runs `test_derivative.py`. Appendix A derives the 200-point sampling rule, the bounds on discarded and aliased frequencies and the subdivision into 512 parameter cells. There are 4,096 derivative bounds, one for each cell, calibration and coordinate.
* `format.py`, `approx.py` and `make_tables.py` create the C++ input arrays and check the rational Bernstein inequalities in Appendix B.
* `cover.py` checks the rational partitions in `partition.txt` recursively on slabs. A row with index pair i/n represents the entire closed interval [i/n,(i+1)/n] for that coordinate. The leading integer selects a calibration.
* `check.cpp` checks all 4,096 tensor coefficients in each box. `ival.hpp` implements outward rounding. `faces.hpp` encloses the face values. `shape.hpp` handles interpolation and its remainder. `phase.hpp` verifies the bound uniformly over the phase torus. The two covers have 4,158 and 4,160 boxes.

## Free boundary

The mathematical specification is in §13. The main runner invokes `free-check.py` on `free-edits.json`. The following two commands check just this estimate.

~~~sh
python3 -B free-check.py
python3 -B audit-free.py
~~~

Each row [a,t,W,j,P] specifies the slope interval [a/30000,t/30000], a displacement width W/(30000 × 10⁸), a bound j on competing pairs and the point coordinates P scaled by 10⁸. The main program compares quadratic irrationals exactly and scans a bounding rectangle. The second program generates candidate offsets near each target and uses rational bounds on √3. Both verify a gain of at least 0.0211 in area units per unit length. There are 23 contiguous closed intervals and 239 coordinate pairs in total.

These are executable arithmetic checks of specified inequalities. Their application to packings relies on the mathematical arguments in the manuscript.

## Supplementary checks

Run this optional command from inside `check`. Do not run it simultaneously with the main verifier in the same directory because they both write two generated headers.

```sh
sh audit/run.sh
```

This includes the second free-boundary implementation, recomputes the derivative bounds by alternative formulas and tests the transfer to the C++ checker. See [the local record](supplement.txt). These internal cross-checks use the same mathematical definitions and share input data. They do not constitute external review.

| File in audit/ | What it checks |
| --- | --- |
| endpoints.py | The last interval by hand, both wall constants, the disk inequalities and the strict final margin |
| independent.py | Fourier coefficients from an independent Bessel series, direct jets at the six poles, radial terms, Chebyshev derivatives and tail bounds |
| boxes.py | The derivative bounds on all 512 cells using finite differences of affine slopes, cotangent polynomials and a separate phase product calculation |
| singular.py | Direct mixed derivatives when the two split rays coincide at a removable pole |
| rays.py | C++ intervals for individual rays, including ties and tiny offsets, length-two edges and the two forced zeros |
| bridge.py | Bernstein error bounds including the triple inequality, and the transfer of all cell bounds to the 8,318 boxes |

The programs compare integer or rational enclosures. A few diagnostic ratios printed after the tests use floating point. The two C++ test harnesses compile in a temporary directory. They expect the usual 64-bit Linux data layout. The main numerical proof is specified in the article and in verify.sh.
