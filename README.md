Local height probabilities and Gibbs measures for the ABF model in regime III
============================================================================

Peiwei Wu, Qian Peng  
December 30, 2026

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

Files and checks
----------------

The paper is in main.pdf. The self-contained LaTeX source is main.tex.
The bibliography is included. CITATION.cff describes the companion
software. The deposit metadata for the preprint are in .zenodo.json.

Run the following commands in the directory containing these files.
Check the distributed PDF before recompiling, as a local build may change
the PDF timestamp and checksum.

    shasum -a 256 -c SHA256SUMS.txt
    python3 -I -B verify.py
    python3 -I -B verify.py --tables
    tectonic main.tex

The verifier requires Python 3.8 or later and uses only the standard
library. The optional tables show the separate square and path sequences.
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
