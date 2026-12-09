TECTONIC ?= tectonic
PYTHON ?= python3
.PHONY: all pdf figures check
all: pdf
pdf:
	$(TECTONIC) --keep-logs --keep-intermediates main.tex
	$(TECTONIC) --keep-logs --keep-intermediates supplement.tex
	$(TECTONIC) --keep-logs --keep-intermediates main.tex
	$(TECTONIC) --keep-logs --keep-intermediates supplement.tex
figures:
	$(PYTHON) fig_collapse3.py
check:
	$(PYTHON) tools/check_numbers.py
