# Build the PDF from source and (re)build the library.
PDFLATEX ?= pdflatex

pdf: paper.pdf

paper.pdf: $(wildcard source/*.tex) $(wildcard source/*/*)
	cd source && $(PDFLATEX) -interaction=nonstopmode -halt-on-error paper.tex >/dev/null && $(PDFLATEX) -interaction=nonstopmode -halt-on-error paper.tex >/dev/null
	cp source/paper.pdf paper.pdf

clean:
	cd source && rm -f *.aux *.log *.out *.toc *.pdf
.PHONY: pdf clean
