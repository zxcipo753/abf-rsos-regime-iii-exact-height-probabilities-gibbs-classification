# Local height probabilities and Gibbs measures for the ABF model in regime III

Peiwei Wu, Qian Peng

First release December 30, 2026 · Source revision 1.1.0

Qian Peng is the corresponding author (qianpeng@student.unimelb.edu.au).

[Concept DOI](https://doi.org/10.5281/zenodo.25766211) · [First deposit](https://doi.org/10.5281/zenodo.25766212) · [Repository](https://github.com/zxcipo753/abf-rsos-regime-iii-exact-height-probabilities-gibbs-classification)

**Version of the paper.** The revised paper is in [main.tex](main.tex), including the bibliography. The enclosed [main.pdf](main.pdf) is the published [1.0.2 edition](https://doi.org/10.5281/zenodo.25789575). It covers r ≥ 6 and fixed windows. The source revision has not been typeset or deposited.

## Results

For the Andrews–Baxter–Forrester restricted solid-on-solid model in regime III, the extremal DLR measures correspond to the 2(r − 2) ordered pairs of adjacent heights, for every integer r ≥ 3, 0 < p < 1 and 0 < u < π/r. At r = 3 the two checkerboards are forced.

* **Theorem A** gives exponential convergence in total variation on the whole inner square at positive fractional distance from the boundary. A legal change at s perimeter sites costs at most an additional factor exp(Cs) in the bound. Exponential convergence persists if at most ηn perimeter heights are legally changed, for a sufficiently small η depending on the parameters and the clearance. The one-site law is the normalized ABF series, with the ordered pair reversed on the other sublattice.
* **Theorem B** gives the periodic simplex, full extremality and exponential convergence in mean total variation conditional on the exterior in each phase. Proposition 8.3 bounds the correlation of square-integrable functions on separated half-planes within a phase. It gives an upper bound on the decay factor without an attainment claim.
* **Theorem C** gives both diagonal periods for every extremal DLR law. Only this step uses the annulus argument in Section 9.

Equation (21) separates the side length n in faces from the independent even path cutoff m. At fixed x the path error is asymptotic to a positive multiple of x^(m+1) for every terminal edge on a nonconstant initial sublattice. It is zero on a frozen sublattice.

## Formalization and scope

The separate [Stage-1 Lean 4 companion](https://github.com/zxcipo753/abf-rsos-regime-iii-exact-height-probabilities-gibbs-classification/releases/download/v1.0.1/Abf-lean4-stage1-v101.tar.gz) has SHA-256 `64ecfbd58145c2c76fc3374b4644a9ff3326948d1ead5297d6a338cfca7f07aa`. Its `verification.json` identifies the 1.0.0 and 1.0.1 files. Its line numbers and recorded runs refer to those editions. The proofs cover the unchanged bound (12) for every legal terminal edge, even cutoff including zero and 0 < x < 1. The finite square results assume r ≥ 6. The real inversion and braid calculations assume the four-variable Riemann relation for the theta product. The path bound is independent of that hypothesis.

The spectral estimates, sharp path asymptotics, physical convergence in (21), identification of the plane law, perimeter stability, conditional variation, correlation bound and DLR classification are analytic. None of Theorems A–C is fully formalized. See the archive's `SCOPE.md` for the individual statements.

## Finite checks

Use Python 3.8 or later with the standard library. Check the supplied files before any local build changes the PDF checksum.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
python3 -O -I -B -W error verify.py
python3 -I -B -W error verify.py --tables
```

The integer checks include forced paths for r = 3. For r = 4, 5, 6, 7 they cover quotient dimensions, path counts through energy 12, single late straight steps through position 8, parity, reflection, visit counts and sample boundary extensions. Floating-point tests cover local identities, small transfer matrices, the strip kernel, a rotated cylinder, square contractions, path probabilities and the surface series. These tests are independent of the analytic proofs.

For r = 6, boundary (1, 2), p = 0.011 and u/(π/r) = 0.368, the central probability of height 1 is 0.895338457 at n = 12. The path values are 0.761880983 at m = 12 and 0.761880978 at m = 96.

The checksum manifest covers the source, the 1.0.2 PDF, the verifier, this README, CITATION.cff and .zenodo.json. The preprint is licensed under CC BY 4.0.

## Version history

* 1.1.0 extends the parameter range and the window estimate, treats perimeter perturbations, gives the leading path error and a logarithmic remainder for the pinned surface cost, and quantifies dependence within a phase.
* 1.0.2 organizes the arguments into named statements and adds a dependency roadmap.
* 1.0.1 records the scope of the formal companion.
* 1.0.0 is the first release.
