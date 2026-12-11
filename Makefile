PAPERS := $(sort $(dir $(wildcard papers/*/Makefile)))

pdfs:
	for p in $(PAPERS); do $(MAKE) -C $$p pdf || exit 1; done

test:
	for p in $(PAPERS); do if [ -d $$p/lib ]; then $(MAKE) -C $$p test || exit 1; fi; done

# Copy each paper's PDF to dist/<paper-folder>.pdf, for uploading to Zenodo as separate files.
dist:
	mkdir -p dist
	for p in $(PAPERS); do cp $$p/paper.pdf dist/$$(basename $$p).pdf; done

.PHONY: pdfs test dist
