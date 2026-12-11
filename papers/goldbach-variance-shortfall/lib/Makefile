CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: primelab/libparacount.so

primelab/libparacount.so: primelab/paracount.c
	$(CC) -O2 -shared -fPIC -o $@ $<

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/libparacount.so

.PHONY: all test clean
