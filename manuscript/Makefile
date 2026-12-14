TECTONIC ?= tectonic
PYTHON ?= python3
.PHONY: all pdf figures
all: pdf
pdf:
	$(TECTONIC) --keep-logs --keep-intermediates main.tex
	$(TECTONIC) --keep-logs --keep-intermediates supplement.tex
	$(TECTONIC) --keep-logs --keep-intermediates main.tex
	$(TECTONIC) --keep-logs --keep-intermediates supplement.tex
figures:
	$(PYTHON) fig_bulk_traces.py
	$(PYTHON) fig_phase_focused.py
	$(PYTHON) fig_active_branch.py
	$(PYTHON) fig_fronts.py
	$(PYTHON) fig_relabel.py
	$(PYTHON) fig_window_lifetimes.py
	$(PYTHON) fig_eta_rule.py
	$(PYTHON) fig_p09.py
	$(PYTHON) fig_lazy.py
	$(PYTHON) fig_drop_fates.py
	$(PYTHON) fig_drop_law.py
	$(PYTHON) fig_nucleation.py
	$(PYTHON) fig_life_L.py
	$(PYTHON) fig_general_fates.py
	$(PYTHON) fig_collapse.py
	$(PYTHON) fig_sync.py
	$(PYTHON) tools/make_tables.py
