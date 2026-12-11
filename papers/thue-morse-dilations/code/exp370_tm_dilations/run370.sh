#!/bin/sh
# Exp 370 registered runs (pred370.txt).
cd "$(dirname "$0")"
python3 tm370.py check > check370_out.txt
python3 tm370.py theory > theory370_out.txt
python3 tm370.py fresh > fresh370_out.txt
