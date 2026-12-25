#!/bin/zsh
# usage: run_main.sh THI class...
thi=$1; shift
for c in "$@"; do
  s=$(date +%s)
  for ch in 0 1 2 3 4 5 6 7; do echo $ch; done | xargs -P 4 -I{} nice ./mainN class$c.txt {} 0.5 $thi > main_class${c}_$thi.txt 2>&1
  e=$(date +%s)
  awk -v c=$c -v t=$((e-s)) -v thi=$thi '/chart/{ if($0 ~ /NOT PROVED/) bad=1; for(i=1;i<=NF;i++){ if($i=="boxes")b+=$(i+1); if($i=="leaves")l+=$(i+1); if($i=="stuck")st+=$(i+1);} n++ }
    END{ printf "class %s tau in [0.5,%s] : %s  charts %d boxes %d leaves %d stuck %d  wall %ds\n", c, thi, (bad||n!=8)?"NOT PROVED":"PROVED", n,b,l,st,t }' main_class${c}_$thi.txt
done
