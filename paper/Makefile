.PHONY: all
all:
	mkdir -p build/print
	OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$(CURDIR)/build/mpl" python3 -B make_figures.py
	latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=build/print paper.tex > build/print/latexmk.log || (tail -40 build/print/latexmk.log && exit 1)
	! grep -E 'undefined|Overfull|multiply defined' build/print/paper.log
	cp build/print/paper.pdf paper.pdf
