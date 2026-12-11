#!/bin/bash
# Exp 202: z-measure enumeration with factorial moments of the number of large rows (primelab/zmeas ... fm).
# usage: ./run202.sh "40 60" "0.5 0.75 1.25 1.5 2 3"   -> lam202/lam_z{z}_n{n}.txt   (n = 100: ~3 min per z)
cd "$(dirname "$0")"
Z=../../lib/primelab/zmeas
mkdir -p lam202
for n in $1; do for z in $2; do
  $Z $z 0 $n fm > lam202/lam_z${z}_n${n}.txt &
done; wait; done
echo done
