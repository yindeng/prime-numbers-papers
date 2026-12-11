#!/bin/sh
# Runs every test of models.tex; output is collected in results.txt.  About 5 minutes, 2 GB of memory.
cd "$(dirname "$0")"
{
for t in test_local.py test_coeffs.py test_model.py test_misc.py; do
  echo "=================== $t ==================="
  python3 "$t" || echo "FAILED: $t"
done
} > results.txt 2>&1
grep -c "^PASS" results.txt
grep -n "FAILED\|Traceback" results.txt
