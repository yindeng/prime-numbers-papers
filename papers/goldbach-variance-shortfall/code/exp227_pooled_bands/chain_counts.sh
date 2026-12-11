#!/bin/bash
# exp 227: full counts at the twelve new bands, 3 workers, sequential
cd "$(dirname "$0")"
for N1 in 550000 605000 665500 732050 805256 885780 1100000 1210000 1331000 1464100 1610510 1771562; do
  python3 run227.py $N1 3 >> run227.log 2>&1
done
echo "CHAIN_COUNTS_DONE" >> run227.log
