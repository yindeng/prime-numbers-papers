#!/bin/bash
# exp 227: after the 1e7 slicing check, the far term at independent windows above 1e7 (one core)
cd "$(dirname "$0")"
until grep -q "S=40" check227_1e7.log 2>/dev/null || grep -q Traceback check227_1e7.log 2>/dev/null; do sleep 30; done
python3 farhigh227.py 1.5e7 2e7 3e7 >> farhigh227.log 2>&1
echo "CHAIN_HIGH_DONE" >> farhigh227.log
