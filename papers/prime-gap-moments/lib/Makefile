CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/gapcov primelab/hlsums primelab/wincount

primelab/gapcov: primelab/gapcov.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/hlsums: primelab/hlsums.c
	$(CC) -O3 -fopenmp -o $@ $< -lm

primelab/wincount: primelab/wincount.c
	$(CC) -O3 -march=native -fopenmp -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/gapcov primelab/hlsums primelab/wincount

.PHONY: all test clean
