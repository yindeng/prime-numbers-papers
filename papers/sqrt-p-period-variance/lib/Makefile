CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/cfperiod

primelab/cfperiod: primelab/cfperiod.c
	$(CC) -O3 -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/cfperiod

.PHONY: all test clean
