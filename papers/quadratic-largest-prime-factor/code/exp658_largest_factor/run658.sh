#!/bin/bash
# Exp 658 test. Usage: run658.sh BINARY  (writes out658.txt and out658_ana.txt)
$1 100000000 200000000 > out658.txt
python3 ana658.py out658.txt 100000000 200000000 20000 > out658_ana.txt
