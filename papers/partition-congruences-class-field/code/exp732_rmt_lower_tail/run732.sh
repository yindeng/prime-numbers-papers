#!/bin/bash
# Exp 732: usage ./run732.sh WORKDIR (receives the a_p files, not committed)
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
s=$(date +%s)
../../lib/primelab/ecapbsgs -1296 11664 -2 -3 15600000 > "$W/ap37.txt" &
../../lib/primelab/ecapbsgs -7155 219726 -1 1 31100000 > "$W/ap66.txt"
wait
(cd ../../lib && python3 -m primelab.twistfam 37a "$W/ap37.txt" 300001 400000) > out732_37a.txt &
(cd ../../lib && python3 -m primelab.twistfam 66a "$W/ap66.txt" 500001 600000) > out732_66a.txt
wait
echo "seconds $(( $(date +%s) - s ))" > time732.txt
for c in 37a 66a; do
  python3 rmt732.py $c out732_$c.txt > rmt732_$c.txt
  python3 ../exp731_twist_discretisation/disc731.py $c out732_$c.txt > ln732_$c.txt
done
