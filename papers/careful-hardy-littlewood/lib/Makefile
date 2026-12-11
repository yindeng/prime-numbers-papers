CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/dualcount primelab/dualsp primelab/echo primelab/omegajoint primelab/omegapoll primelab/omegawin primelab/sqclass

primelab/dualcount: primelab/dualcount.c
	$(CC) -O3 -fopenmp -o $@ $< -lquadmath -lgmp -lm

primelab/dualsp: primelab/dualsp.c
	$(CC) -O3 -o $@ $< -lm

primelab/echo: primelab/echo.c primelab/omegaseg.h primelab/pollard.h
	$(CC) -O3 -march=native -fopenmp -o $@ $< -lm

primelab/omegajoint: primelab/omegajoint.c primelab/omegaseg.h
	$(CC) -O3 -fopenmp -o $@ $< -lm

primelab/omegapoll: primelab/omegapoll.c primelab/pollard.h
	$(CC) -O3 -o $@ $<

primelab/omegawin: primelab/omegawin.c primelab/omegaseg.h
	$(CC) -O3 -fopenmp -o $@ $< -lm

primelab/sqclass: primelab/sqclass.c
	$(CC) -O3 -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/dualcount primelab/dualsp primelab/echo primelab/omegajoint primelab/omegapoll primelab/omegawin primelab/sqclass

.PHONY: all test clean
