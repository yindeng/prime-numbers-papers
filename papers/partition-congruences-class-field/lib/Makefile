CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/ecap primelab/ecapbsgs primelab/mockf primelab/sptmod

primelab/ecap: primelab/ecap.c
	$(CC) -O2 -o $@ $<

primelab/ecapbsgs: primelab/ecapbsgs.c primelab/ecbsgs.h
	$(CC) -O2 -o $@ $< -lm

primelab/mockf: primelab/mockf.c
	$(CC) -O3 -fopenmp -o $@ $<

primelab/sptmod: primelab/sptmod.c
	$(CC) -O3 -fopenmp -o $@ $<

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/ecap primelab/ecapbsgs primelab/mockf primelab/sptmod

.PHONY: all test clean
