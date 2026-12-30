Local height probabilities and Gibbs measures for the ABF model in regime III
============================================================================

Peiwei Wu, Qian Peng  
December 30, 2026 · 1.0.1

[Zenodo concept DOI](https://doi.org/10.5281/zenodo.25766211) · [Original deposit](https://doi.org/10.5281/zenodo.25766212)

Qian Peng is the corresponding author (qianpeng@student.unimelb.edu.au).

Peiwei Wu · https://orcid.org/0009-0008-3096-1669  
Qian Peng · https://orcid.org/0009-0009-2486-2485

https://github.com/zxcipo753/abf-rsos-regime-iii-exact-height-probabilities-gibbs-classification

Results
-------

The paper treats the Andrews–Baxter–Forrester restricted solid-on-solid
model in regime III for every integer r ≥ 6, every 0 < p < 1 and every
0 < u < π/r. The perimeter alternates between two adjacent heights.

Theorem A gives exponential convergence in total variation for fixed windows
at positive fractional distance from all four sides. The one-site law is
the normalized ABF series. Equation (21) separates the physical side length
n in faces from the independent even path cutoff m. On odd sites the
ordered boundary heights are exchanged.

Theorem B identifies the 2(r − 2) limiting laws as extremal DLR measures
and describes the periodic simplex. Theorem C proves that every extremal
law has both diagonal periods. Only this last step uses Section 9.

Stage-1 formalization
---------------------

The separate companion `Abf-lean4-stage1-v101.tar.gz` proves
(12) from the legal paths and the positive product factors for every
even cutoff, including zero, and every 0 < x < 1. It also treats the
finite square law. The real inversion and braid calculations assume the
four-variable Riemann relation for the theta product. The proof of (12)
is independent of that hypothesis.

The physical error in (21), the identification of the plane marginal,
the spectral estimates and the DLR classification are outside these
proofs. None of Theorems A–C, Propositions 2.1 and 6.1 or Lemma 9.1
is fully formalized. The companion's SCOPE.md lists the hypotheses,
and verification.json identifies both the original source and this
revision. The archived proof evidence comes from the original runs.

Files and checks
----------------

The paper is in main.pdf. The self-contained LaTeX source is main.tex.
The bibliography is included. CITATION.cff describes the companion
software. The deposit metadata for the preprint are in .zenodo.json.

Run the following commands in the directory containing these files.
Check the distributed PDF before recompiling, as a local build may change
the PDF timestamp and checksum.

    shasum -a 256 -c SHA256SUMS.txt
    python3 -I -B -W error verify.py
    python3 -O -I -B -W error verify.py
    python3 -I -B -W error verify.py --tables
    SOURCE_DATE_EPOCH=0 tectonic main.tex

The verifier requires Python 3.8 or later and uses only the standard
library. All checks run with or without optimization. The optional tables show the separate square and path sequences.
For r = 6, boundary heights (1, 2), p = 0.011 and u/(π/r) = 0.368, the
central probability of height 1 is 0.895338457 at n = 12. The path values
are 0.761880983 at m = 12 and 0.761880978 at m = 96.

For r = 6 and 7 the integer checks cover the cup quotient dimensions,
path counts through energy 12, reflection, parity, square visit counts and
sample boundary extensions. Floating-point checks cover local identities,
small transfer matrices, the strip kernel, the rotated cylinder, two
square contractions, path probabilities and the surface series. The
uniform estimates, infinite-volume limits and classification are analytic
arguments in the paper.

The checksum manifest covers main.tex, main.pdf, verify.py, README.md and
CITATION.cff. The preprint is licensed under CC BY 4.0.


## Release Notes
- **v1.0.2 (2026-12-30)**: Structural elegance upgrade organizing the manuscript into named theorem, proposition, lemma, and proof environments with full one-to-one preservation of all statements, bounds, and verification checks (independent blind regression audit: 0 P0 / 0 P1 / 0 P2 on manuscript text; original first-release date preserved).
