# Verification package

Companion to the manuscript *"The Hilbert–Schmidt Grothendieck inequality with constant one when one party has at most four settings"* by Srikanth Putumbaka (ORCID 0009-0006-0069-2344; preprint, December 2026).

The manuscript proves, with computer assistance, that for every real 4×N matrix M and all unit vectors u_x, v_y

    || sum_{x,y} M_xy u_x v_y^T ||_F  <=  max_{s,t in {±1}} s^T M t ,

hence the same inequality whenever min(n,m) ≤ 4. This package contains everything needed to re-run the computations.

## Quick start

    PY=/path/to/python3 sh verify_all.sh

Requirements: a C compiler (`cc`), Python ≥ 3.10 with the packages in `requirements.txt` (numpy, scipy, sympy; `pycddlib-standalone` is used only by two optional scripts),
about 4 GB of memory. Roughly 45–60 minutes with 8 cores. The script stops at the first failure; success ends with `ALL CHECKS PASSED`. Logs go to `log/`.
The script overwrites the recorded outputs under `hsg/out/` and the tables under `paper/` with freshly computed ones, so verify `SHA256SUMS` (`shasum -a 256 -c SHA256SUMS`) before running it.

Notation: comments in the programs use T, u, w for what the manuscript calls J, ν, ω (pinned set and chart coordinates in the thin region).

## What is checked

| Step | Statement in the manuscript | Programs |
|---|---|---|
| 2 | 20 rays, 988 vertices, 26 classes (exact integer arithmetic) | `hsg/indep4N/rays.py`, `compare_and_small.py` |
| 3 | classes 0–13 are sums of CHSH/trivial matrices; classes 16,17,18,19,20,22,23 follow from the atoms 14,15,21,24,25 (exact rational certificates) | `hsg/chsh_lp.py`, `hsg/implied_exact.py` |
| 4 | main region 1/2 ≤ τ ≤ 0.999, classes 14–25 | (P1) `hsg/bnb_ivm.c`; (P2) `hsg/verify_iv.py` |
| 5 | thin region 0 ≤ σ ≤ 0.002, classes 14–25 | (P1) `hsg/lemma2.py`, `hsg/models2.py`, `hsg/ivnp.py` |
| 6 | both regions again, classes 9–25, independent implementation | (P3) `hsg/indep4N/modelprove.c`, `thinN.c`, `mainN.c` |
| 7 | the two Gisin 4×4 matrices (not needed for the theorem) | `hsg/bnb_iv.c`, `hsg/lemma2.py` |
| 8 | tables of the manuscript regenerated from the outputs | `paper/make_tables.py` |

Recorded outputs of the original runs are in `hsg/out/`, `hsg/indep/` and `hsg/indep4N/`. `hsg/NOTES_sections_8-13.md` is the unedited working log of the proof, including
dead ends and the errors that were found and corrected.

## What "verified" means here, and what it does not

* Rigour of the interval computations rests on IEEE-754 correct rounding of + − × ÷ sqrt (every result is widened by one unit in the last place), on the programs, and on
  the mathematical arguments in the manuscript. The C programs must be compiled without fast-math and without fused multiply–add (`-ffp-contract=off`).
* (P1), (P2), (P3) are independently written programs, but all were written by instances of the same AI system (see the section "Author contributions and use of AI tools" of the manuscript) and share the
  mathematics. They are not a substitute for human review or for a formal proof.
* Nothing here has been formalised in a proof assistant or peer reviewed.

## Licence

Code: MIT licence (file `LICENSE`). Manuscript text: CC BY 4.0.
