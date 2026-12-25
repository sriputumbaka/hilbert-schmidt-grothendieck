#!/bin/zsh
# Reproduces the independent verification (run from this directory). PY = python with numpy/scipy/sympy (cdd only for cdd_cross.py).
PY=${PY:-python3}
cc -O2 -ffp-contract=off -o modelprove modelprove.c -lm
cc -O2 -ffp-contract=off -o thinN thinN.c -lm
cc -O2 -ffp-contract=off -o mainN mainN.c -lm
$PY rays.py | tee rays_out.txt                 # JOB 1: rays, vertices of Pi (own exact DD), classes
$PY compare_and_small.py | tee compare_out.txt # compare with author's json; exact trivial/CHSH decompositions for classes 00-08
$PY cdd_cross.py | tee cdd_cross_out.txt
$PY faces4N.py | tee faces4N_out.txt           # tight faces (exact) and the list of models
$PY gen.py 3 | tee gen_out.txt                 # model constants (modelprove) -> models_out.txt, class??.txt
$PY check_rho.py | tee check_rho_out.txt
CL=(09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25)
./run_thin.sh 2e-3 $CL | tee thin_summary_2e-3.txt     # JOB 2
./run_main.sh 0.999 $CL | tee main_summary_0.999.txt   # JOB 3
$PY falsify.py > falsify_out.txt; $PY falsify_models.py > falsify_models_out.txt
