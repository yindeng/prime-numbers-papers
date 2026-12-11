CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/wdickman

primelab/wdickman: primelab/wdickman.c
	$(CC) -O2 -o $@ $< -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/wdickman

.PHONY: all test clean
