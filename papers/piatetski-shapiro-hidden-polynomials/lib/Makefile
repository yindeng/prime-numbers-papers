CC ?= gcc
PYTHON ?= python3
CFLAGS ?= -O3 -fPIC

all: 

test: all
	$(PYTHON) -m pytest -q tests

clean:
	rm -f primelab/*.so

.PHONY: all test clean
