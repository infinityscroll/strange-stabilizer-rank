LATEX=pdflatex
JOB=strange_stabilizer_rank

.PHONY: all clean

all:
	$(LATEX) -jobname=$(JOB) -interaction=nonstopmode -halt-on-error main.tex
	bibtex $(JOB)
	$(LATEX) -jobname=$(JOB) -interaction=nonstopmode -halt-on-error main.tex
	$(LATEX) -jobname=$(JOB) -interaction=nonstopmode -halt-on-error main.tex
	mkdir -p ../output/pdf
	cp $(JOB).pdf ../output/pdf/$(JOB).pdf

clean:
	rm -f $(JOB).aux $(JOB).bbl $(JOB).blg $(JOB).log $(JOB).out $(JOB).pdf
