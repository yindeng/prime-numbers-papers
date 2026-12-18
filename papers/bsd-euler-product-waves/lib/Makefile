CC ?= gcc
PYTHON ?= python3

# ecbsgs.h is a header, compiled by the code that includes it (code/exp776_bsd_product/pp776.c) and by its test.
all:

test: all
	$(PYTHON) -m pytest -q tests

clean:

.PHONY: all test clean
