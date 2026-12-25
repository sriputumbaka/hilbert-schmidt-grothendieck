# Reproducing the computer-assisted proofs (Hilbert–Schmidt Grothendieck inequality, min(n,m) ≤ 4)

All commands from the repository root. Python = `python3` (numpy, scipy, sympy, pycddlib-standalone). C: `cc -O2 -ffp-contract=off -pthread` (no fast-math, no FMA).
Rigour rests on IEEE-754 correct rounding of + − × ÷ sqrt (each result widened by one ulp), on the code, and on the hand derivations in NOTES_sections_8-13.md §§8–12.

    mkdir -p build   # then also: python3 hsg/chsh_lp.py ; python3 hsg/implied_exact.py  (CHSH-implied classes; five atoms, exact)
    cc -O2 -ffp-contract=off -pthread hsg/bnb_iv.c  -o build/bnb_iv  -lm
    cc -O2 -ffp-contract=off -pthread hsg/bnb_ivm.c -o build/bnb_ivm -lm
    cc -O2 -ffp-contract=off -pthread hsg/lemma_iv.c -o build/lemma_iv -lm

1. Facets of the 4×4 correlation polytope (exact): `python3 hsg/facets44_exact.py enum && python3 hsg/facets44_exact.py classify`  → 27,968 facets, 4 classes.
2. Gisin I (β=10): main `./build/bnb_iv -2 2 1 1 1 2 -2 -1 1 1 2 -2 2 1 1 2 10 1e-6 8`; thin `./build/lemma_iv -2 2 1 1 1 2 -2 -1 1 1 2 -2 2 1 1 2 10 1e-4 1.0000001e-2 8`
   (or `cd hsg && ../python3 lemma2.py "[[-2,2,1,1],[1,2,-2,-1],[1,1,2,-2],[2,1,1,2]]" 10 1e-4`).
   Independent: `python3 hsg/verify_iv.py lemma "[[-2,2,1,1],[1,2,-2,-1],[1,1,2,-2],[2,1,1,2]]" 10 1e-4` and `... main ... 10 1e-5`.
3. Gisin II (β=6): main `./build/bnb_iv 2 1 1 0 1 -1 -1 -1 1 -1 -1 1 0 -1 1 0 6 1e-3 8` (1e-5 takes ~25 min); thin `cd hsg && ../python3 lemma2.py "[[2,1,1,0],[1,-1,-1,-1],[1,-1,-1,1],[0,-1,1,0]]" 6 2e-3`.
   Independent: `python3 hsg/verify_iv.py main "[[2,1,1,0],[1,-1,-1,-1],[1,-1,-1,1],[0,-1,1,0]]" 6 1e-3`; thin region: hsg/indep/ (`cc -O2 -ffp-contract=off -o models models.c -lm && ./models`; `cc -O2 -ffp-contract=off -o thin thin.c -lm`, run `./thin c` for c = 0..7; σ ≤ 2e-5).
4. 4×N: `python3 hsg/rays4.py vertices` (20 rays, 988 vertices, 26 classes → hsg/out/rays4_classes.json);
   main region `python3 hsg/run4N.py main 1e-3` (fails, as it must, on the three CHSH-type classes 02, 05, 07, which have ≤ 3 columns);
   thin region `python3 hsg/run4N.py lemma 2e-3 9 25` (class 14 needs `LEMMA2_MAXOPEN=4e7` and ~6 min, ~3 GB of memory);
   independent main region `python3 hsg/run4N_verify.py 1e-3 9 25`.
5. Model constants alone: `cd hsg && ../python3 models2.py`.
6. Proposition G sanity check: `python3 hsg/propG_check.py`.

Recorded outputs: hsg/out/ (bnb_iv_runs.txt, proof_G1.txt, verify_iv_G1.txt, lemma2_*.txt, 4N/…), hsg/indep/*_out.txt.
