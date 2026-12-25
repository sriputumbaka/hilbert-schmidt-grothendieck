#!/bin/zsh
# usage: run_thin.sh SIG1 class...
sig=$1; shift
for c in "$@"; do
  s=$(date +%s)
  for ch in 0 1 2 3 4 5 6 7; do echo $ch; done | xargs -P 4 -I{} nice ./thinN class$c.txt {} $sig > thin_class${c}_$sig.txt 2>&1
  e=$(date +%s)
  awk -v c=$c -v t=$((e-s)) -v sig=$sig '{ if($0 ~ /NOT PROVED/) bad=1; for(i=1;i<=NF;i++){ if($i=="boxes")b+=$(i+1); if($i=="split")sp+=$(i+1); if($i=="A")a+=$(i+1); if($i=="FACE")f+=$(i+1); if($i=="FA")fa+=$(i+1); if($i=="C1")c1+=$(i+1); if($i=="stuck")st+=$(i+1);} n++ }
    END{ printf "class %s sigma1=%s : %s  charts %d boxes %d split %d A %d FACE %d FA %d C1 %d stuck %d  wall %ds\n", c, sig, (bad||n!=8)?"NOT PROVED":"PROVED", n,b,sp,a,f,fa,c1,st,t }' thin_class${c}_$sig.txt
done
