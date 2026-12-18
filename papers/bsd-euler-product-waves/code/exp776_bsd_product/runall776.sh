#!/bin/sh
# Usage: runall776.sh X OUTFILE   (all curves of curves776.txt)
X=$1; OUT=$2; : > $OUT
grep -v '^#' curves776.txt | while read r N a1 a2 a3 a4 a6 A B bad; do
  echo "E $N rank $r" >> $OUT
  ./pp776 $A $B $bad $X >> $OUT
done
