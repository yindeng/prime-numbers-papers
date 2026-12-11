#!/bin/bash
# exp 227: second counts chain, the same bands from the top down, 2 workers (run227.py skips done or locked bands)
cd "$(dirname "$0")"
for N1 in 1771562 1610510 1464100 1331000 1210000 1100000 885780; do
  python3 run227.py $N1 2 >> run227b.log 2>&1
done
echo "CHAIN_COUNTS2_DONE" >> run227b.log
