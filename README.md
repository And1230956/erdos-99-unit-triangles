# Many vertex-disjoint unit triangles in minimum-diameter planar packings

**Andrew Ye** · Revised 30 December 2026 · Unrefereed research draft

[Read the 67-page manuscript](E99-Andrew-Ye-2026-12-30.pdf) · [LaTeX source](source/recovery.tex) · [Computational supplement](source/anc/README.txt)

[Hunter Clinton's Lean proof](https://doi.org/10.5281/zenodo.25620199) establishes the existence of a unit equilateral triangle in every minimum-diameter planar packing of sufficiently many unit-separated points. This manuscript asks how many such triangles can be chosen without sharing vertices, and how widely they can be distributed.

## Proposed results

For a set of $n$ points in the plane with all mutual distances at least one, let $D_n$ be the minimum possible diameter. Write $D$ for the diameter of the configuration under consideration. The positive constants below are independent of $n$ and may differ between results.

| Result | Claim for sufficiently large configurations |
| --- | --- |
| Theorem 1.1, p. 1 | Every global minimizer contains at least $c\sqrt{n}$ pairwise vertex-disjoint unit equilateral triangles. |
| Theorem 1.2, p. 1 | The sum of the capacity deficit and the deficit in the number of hull boundary sites is at least $cD$. This estimate concerns arbitrary packings. |
| Corollary C.12, p. 62 | The triangle count extends to local minima with $D\le D_n+\delta$. The estimate on the population of a thin boundary layer holds throughout this diameter range. |
| Theorem D.1, p. 64 | For each support defined in Appendix C, one can choose at least $cD$ vertex-disjoint triangular faces in its unit-edge graph. Every disk of radius $r\ge 1$ contains at most $32r$ of the chosen centroids, simultaneously for all centers and radii. This holds for the same local minima, including all global minimizers. |

There is no explicit threshold for $n$. An arbitrarily small dilation can destroy all exact unit contacts, so the triangle bound for local minima does not follow from a diameter bound alone.

## Reading the argument

- **Pages 1–2 and 42** compare the proposed strengthening with the qualitative theorem. See [Clinton's formal statement](https://github.com/HAClinton/erdos99-lean/blob/9b6fb00edb36e2997ea757fab97ef02ad00e53ec/README.md#L35-L56) and [the face count in his written argument](https://github.com/HAClinton/erdos99-lean/blob/9b6fb00edb36e2997ea757fab97ef02ad00e53ec/text/PROOF_FINAL.md#L378-L385).
- **Appendix C** starts from a hypothetical sequence of minimizers with $o(D)$ vertex-disjoint unit triangles. Equations (C.9) and (C.10) retain the triangular face count. The argument aims to force nearly $\pi D$ hull boundary sites.
- **Lemma 5.1 and Theorem 1.2** rule out that boundary count at minimum diameter. Sections 6–19 and Appendices A–B develop the comparison of lattice orientations and boundary replacements.
- **Appendix D** addresses concentration through a covering estimate in Lemma D.2. The main square-root bound does not depend on this appendix.

## Reproduce the materials

With a recent TeX Live installation including latexmk and pdfLaTeX, run `make paper` from this directory. The new PDF appears at `build/paper/recovery.pdf`. The distributed PDF stays untouched. Alternatively, run `latexmk -pdf -interaction=nonstopmode -halt-on-error recovery.tex` in a copy of [source](source/).

These commands run offline in a POSIX environment. See the [computational instructions](source/anc/check/README.md) for Python and C++ requirements.

```sh
make integrity
make coordinates
make verify JOBS=4
make audit
```

The checks run in separate working copies. The main numerical check covers 8,318 boxes and 23 boundary intervals. The [Lean files](source/anc/lean/README.md) verify restricted finite arithmetic statements. Their recorded results each identify the inputs used.

## Scope and provenance

The December 30 revision of the December 20 draft updates the framing, references and comparison with existing work. The main mathematical arguments, manuscript text and verification programs were generated with OpenAI Codex. Earlier explorations used the OpenAI Responses API. The data and verifiers require no model access. Section 19 gives the disclosure in the manuscript.

The full quantitative proof awaits independent scrutiny. Clinton's formalization establishes the earlier existence theorem. The material here makes no claim of priority or of full formal verification.
