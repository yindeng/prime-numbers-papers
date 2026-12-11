#!/bin/bash
# exp 227: terms for the finished fresh bands now, the last one when its count lands
cd "$(dirname "$0")"
for N1 in 2200000 2420000; do python3 terms227.py $N1 10 >> terms227c.log 2>&1; done
until [ -f run227_2662000.npz ]; do sleep 30; done
python3 terms227.py 2662000 10 >> terms227c.log 2>&1
echo "CHAIN_C_DONE" >> terms227c.log
