CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/oneswap primelab/winsum primelab/zkext primelab/zmeas

primelab/oneswap: primelab/oneswap.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/winsum: primelab/winsum.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/zkext: primelab/zkext.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/zmeas: primelab/zmeas.c
	$(CC) -O2 -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/oneswap primelab/winsum primelab/zkext primelab/zmeas

.PHONY: all test clean
