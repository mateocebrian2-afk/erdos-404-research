#!/bin/bash
# Iterative deepening on the precision H for one start a: usage deepen.sh a timeout_per_try
a=$1; tl=$2
for H in 8000 32000 128000 400000; do
  out=$(timeout $tl ./bfs2c $a $H)
  if [ -z "$out" ]; then echo "M($a,2) ?  (no result within ${tl}s at H=$H)"; exit; fi
  case "$out" in *" = "*) echo "$out [H=$H]"; exit;; esac
done
echo "$out"
