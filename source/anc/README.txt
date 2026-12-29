Many vertex-disjoint unit triangles in minimum-diameter planar packings
Computational material for the revised draft of 30 December 2026

Keep the check and lean directories next to each other. A path such as
check/free-check.py in the paper is relative to this directory. The
programs are independent of the TeX build. Check the hashes before
running the programs in a writable working copy.

1. Run sha256sum -c SHA256SUMS from the directory containing this file.
2. See check/README.md for prerequisites and the scope of the tests.
   Run (cd check && sh verify.sh 4) for the two finite estimates.
   Run (cd check && sh audit/run.sh) for supplementary checks.
3. See lean/README.md for the Init-only Lean 4.14.0 files. Run
   (cd lean && python3 compare.py) to match the exact input coordinates.
   Individual Lean commands and their original output are in lean/.

These files address restricted calculations. They do not verify the
entire mathematical argument. No generative model or API key is needed
to replay the checks. The original numerical logs are included.
