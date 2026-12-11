#!/bin/bash
# exp 227: 2-point terms at the twelve new bands (S = 10) and at 6e6 (S = 5), sequential, one core
cd "$(dirname "$0")"
for N1 in 550000 605000 665500 732050 805256 885780 1100000 1210000 1331000 1464100 1610510 1771562; do
  python3 terms227.py $N1 10 >> terms227.log 2>&1
done
python3 terms227.py 6000000 5 >> terms227.log 2>&1
echo "CHAIN_TERMS_DONE" >> terms227.log
