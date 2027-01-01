# Local height probabilities and Gibbs measures for the ABF model in regime III

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)

Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Concept DOI](https://doi.org/10.5281/zenodo.25766211) · [Repository](https://github.com/zxcipo753/abf-rsos-regime-iii-exact-height-probabilities-gibbs-classification)

First release 30 December 2026 · Source revision 1.1.0 dated 1 January 2027

## Results

For the Andrews–Baxter–Forrester model in regime III, the extremal Gibbs measures correspond to the 2(r − 2) ordered adjacent height pairs. The result holds for every integer r ≥ 3, 0 < p < 1 and 0 < u < π/r. At r = 3 the two checkerboards are forced.

* **Theorem A** gives exponential convergence in total variation on the whole inner square at fixed positive fractional clearance. Changing s perimeter heights legally costs a factor of at most exp(Cs) in the bound. This allows a sufficiently small positive fraction of changes. The one-site law is the normalized ABF series, with the pair reversed on the other sublattice.
* **Theorem B** identifies the periodic simplex and proves full extremality and exponential convergence in mean conditional variation within each phase. Proposition 8.2 gives a correlation bound for square-integrable functions on separated half-planes.
* **Theorem C** gives both diagonal periods for every extremal Gibbs law. Every DLR law has a unique representation by the ordered phases.
* **Theorem D** gives a single mixture for all concentric windows of integer radius 0 ≤ a < R, for any distribution of admissible boundary data. The error is at most C(a + 1)/√R and the weights preserve checkerboard probabilities. At r = 4 and isotropy the worst distance to any mixture has order min(1, a/√R) for 1 ≤ a < R.
* **Proposition 10.6** orders the phases within a checkerboard class. With weights chosen for the center alone, the worst error is exp(−Θ(R)) at r = 4, 5 throughout the physical parameter range.

Section 10 constructs the mixture by examining perimeters from the outside in. Its finite-volume upper bound implies the full classification by compactness. The lower bound uses a direct calculation of two spin means on opposite sides of an Ising interface.

The physical side length n and the even path cutoff m are independent. At fixed x the path error is asymptotic to a positive multiple of x^(m+1) on a nonconstant initial sublattice and vanishes on a frozen one. For fixed r ≥ 4 the worst error over x and the terminal edge is exp(−Θ(√m)).

## Finite checks

Run [verify.py](verify.py) with Python 3.8 or later and the standard library.

```sh
python3 -I -B -W error verify.py
python3 -O -I -B -W error verify.py
python3 -I -B -W error verify.py --tables
```

Integer checks cover forced paths at r = 3, quotient dimensions, path coefficients through energy 12, late straight steps, reflection, parity, sweep visits and sample cone extensions. At r = 4 through 10 the program also checks rational matching products, ordered minors and the exceptional two-height inequality. It tests the arithmetic of the dyadic scales separately.

Numerical tests include the face and folded-end identities, transfer matrices, a pinned cylinder, the Green kernel and product, square contractions and surface comparisons. At r = 4 the two-spin calculation is checked against direct transfer on Ising squares of radii 1, 2 and 3. The analytic proofs establish the uniform and infinite-volume results.

For r = 6, boundary (1, 2), p = 0.011 and u/(π/r) = 0.368, the program checks these central probabilities of height 1.

| Calculation | Parameter | Probability |
| --- | --- | ---: |
| Physical square | n = 12 | 0.895338457 |
| Path sum | m = 12 | 0.761880983 |
| Path sum | m = 96 | 0.761880978 |

## Revision history

* 1.1.0 adds the simultaneous mixture bound, its sharp Ising example, the optimal one-site comparison at r = 4, 5 and the uniform path estimate.
* 1.0.3 extends the parameter and window ranges, treats perimeter changes and gives the leading path error, the logarithmic surface remainder and a correlation bound. 1.0.3 was released on GitHub only. The preceding Zenodo release was [1.0.2](https://doi.org/10.5281/zenodo.25789575).
* 1.0.2 organizes the proofs into named statements.
* 1.0.0 is the first release.

The preprint is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## AI Disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
