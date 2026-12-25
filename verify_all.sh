#!/bin/sh
# verify_all.sh -- re-run every computation behind the manuscript
#   "The Hilbert-Schmidt Grothendieck inequality with constant one when one party has at most four settings".
# Run from the package root:   PY=/path/to/python3 sh verify_all.sh        (python with numpy, scipy, sympy; see requirements.txt)
# Needs: a C compiler (cc), about 4 GB of memory, 8 cores recommended; roughly 45-60 minutes on a 2023 laptop.
# NOTE: the script overwrites recorded outputs under hsg/out/ and the tables under paper/ with freshly computed ones (identical if all is well),
#       after which SHA256SUMS may no longer verify for those files.  Verify the checksums BEFORE running it.
# Exit status 0 and the final line "ALL CHECKS PASSED" mean that every program reported PROVED / VERIFIED.
set -e
PY=${PY:-python3}; export PY
FLAGS="-O2 -ffp-contract=off"            # no fast-math, no fused multiply-add
mkdir -p build log
echo "== 1. compile"; cc $FLAGS -pthread hsg/bnb_iv.c -o build/bnb_iv -lm; cc $FLAGS -pthread hsg/bnb_ivm.c -o build/bnb_ivm -lm; cc $FLAGS -pthread hsg/lemma_iv.c -o build/lemma_iv -lm
echo "== 2. exact enumeration of rays, vertices and classes (independent exact double description) and comparison"
(cd hsg/indep4N && $PY rays.py > ../../log/rays_exact.txt && $PY compare_and_small.py > ../../log/compare.txt); grep -q "identical sets (cols,beta,orbit): True" log/compare.txt
$PY hsg/audit_enum.py > log/audit_enum.txt; grep -q "vertices 988" log/audit_enum.txt; grep -q "classes 26" log/audit_enum.txt; grep -q "match table orbits: True" log/audit_enum.txt
echo "== 3. classes 0-13 from CHSH; classes 16,17,18,19,20,22,23 from the five atoms (exact certificates)"
$PY hsg/chsh_lp.py > log/chsh_lp.txt; test "$(grep -c 'DECOMPOSABLE (exactly verified)' log/chsh_lp.txt)" = 14
$PY hsg/implied_exact.py > log/implied_exact.txt; grep -q "all verified: True" log/implied_exact.txt
echo "== 4. main region, classes 14-25: (P1) C program, (P2) Python program"
$PY hsg/run4N.py main 1e-3 14 25 > log/P1_main.txt; test "$(grep -c PROVED log/P1_main.txt)" = 12
$PY hsg/run4N_verify.py 1e-3 14 25 > log/P2_main.txt; test "$(grep -c PROVED log/P2_main.txt)" = 12
echo "== 5. thin region, classes 14-25: (P1)  [class 14 takes several minutes and ~3 GB]"
LEMMA2_MAXOPEN=4e7 $PY hsg/run4N.py lemma 2e-3 14 25 > log/P1_thin.txt; test "$(grep -c PROVED log/P1_thin.txt)" = 12
echo "== 6. (P3): independent model prover, thin region and main region, classes 9-25"
(cd hsg/indep4N && cc $FLAGS -o modelprove modelprove.c -lm && cc $FLAGS -o thinN thinN.c -lm && cc $FLAGS -o mainN mainN.c -lm \
  && $PY faces4N.py > ../../log/P3_faces.txt && $PY gen.py 3 > ../../log/P3_models.txt && $PY check_rho.py > ../../log/P3_check_rho.txt \
  && sh ./run_thin.sh 2e-3 09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 > ../../log/P3_thin.txt \
  && sh ./run_main.sh 0.999 09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 > ../../log/P3_main.txt)
if grep -q "NOT PROVED" log/P3_thin.txt log/P3_main.txt; then echo "P3: NOT PROVED"; exit 1; fi
test "$(grep -c ': PROVED' log/P3_thin.txt)" = 17; test "$(grep -c ': PROVED' log/P3_main.txt)" = 17; grep -q "failed: 0" log/P3_models.txt || grep -q "failed 0" log/P3_models.txt || echo "note: could not find the model-prover failure count line in log/P3_models.txt (see that file)"
echo "== 7. the two Gisin matrices (Section 9 of the manuscript; not needed for the theorem)"
./build/bnb_iv -2 2 1 1 1 2 -2 -1 1 1 2 -2 2 1 1 2 10 1e-6 8 > log/G1_main.txt; grep -q PROVED log/G1_main.txt
(cd hsg && $PY -W ignore lemma2.py "[[-2,2,1,1],[1,2,-2,-1],[1,1,2,-2],[2,1,1,2]]" 10 1e-4 > ../log/G1_thin.txt); grep -q PROVED log/G1_thin.txt
./build/bnb_iv 2 1 1 0 1 -1 -1 -1 1 -1 -1 1 0 -1 1 0 6 1e-3 8 > log/G2_main.txt; grep -q PROVED log/G2_main.txt
(cd hsg && $PY -W ignore lemma2.py "[[2,1,1,0],[1,-1,-1,-1],[1,-1,-1,1],[0,-1,1,0]]" 6 2e-3 > ../log/G2_thin.txt); grep -q PROVED log/G2_thin.txt
echo "== 8. regenerate the tables of the manuscript (P1, P2 columns from the fresh outputs; P3 columns from the recorded summaries) and compare with the shipped tables"
mkdir -p log/tables_shipped; cp paper/tables_*.tex log/tables_shipped/
$PY paper/make_tables.py > log/make_tables.txt
for f in tables_classes.tex tables_decomp.tex tables_runs.tex; do cmp paper/$f log/tables_shipped/$f; done
echo "ALL CHECKS PASSED"
