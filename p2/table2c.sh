#!/bin/bash
# usage: table2c.sh lo hi step H timeout_seconds
lo=$1; hi=$2; step=$3; H=$4; tl=$5
for ((a=lo; a<=hi; a+=step)); do
  out=$(timeout $tl ./bfs2c $a $H)
  if [ -z "$out" ]; then echo "M($a,2) ?  (timeout ${tl}s at H=$H)"; else echo "$out"; fi
done
