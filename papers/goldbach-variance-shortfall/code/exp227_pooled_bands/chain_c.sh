#!/bin/bash
# exp 227, third registration: three fresh bands (3 workers), then their 2-point terms
cd "$(dirname "$0")"
for N1 in 2200000 2420000 2662000; do python3 run227.py $N1 3 >> run227c.log 2>&1; done
for N1 in 2200000 2420000 2662000; do python3 terms227.py $N1 10 >> terms227c.log 2>&1; done
echo "CHAIN_C_DONE" >> terms227c.log
