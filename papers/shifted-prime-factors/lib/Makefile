CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/shiftlaw primelab/shiftomega primelab/winsum

primelab/shiftlaw: primelab/shiftlaw.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/shiftomega: primelab/shiftomega.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

primelab/winsum: primelab/winsum.c
	$(CC) -O2 -fopenmp -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/shiftlaw primelab/shiftomega primelab/winsum

.PHONY: all test clean
