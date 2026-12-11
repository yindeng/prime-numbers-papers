CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/consres

primelab/consres: primelab/consres.c
	$(CC) -O3 -march=native -o $@ $< -lpthread -lm

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/consres

.PHONY: all test clean
