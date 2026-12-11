PAPERS := $(sort $(dir $(wildcard papers/*/Makefile)))

pdfs:
	for p in $(PAPERS); do $(MAKE) -C $$p pdf || exit 1; done

test:
	for p in $(PAPERS); do if [ -d $$p/lib ]; then $(MAKE) -C $$p test || exit 1; fi; done

.PHONY: pdfs test
