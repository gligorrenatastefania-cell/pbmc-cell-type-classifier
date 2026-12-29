# Reproduce everything from scratch: `make all` (downloads ~420 MB of public data, about 1 hour on 4 CPUs).
PYTHON ?= python
NB1 = notebooks/pbmc_cell_types
NB2 = notebooks/02_improvements
NB3 = notebooks/03_harder_tests
NB4 = notebooks/04_better_labels_and_patients

NB5 = notebooks/05_external_patients

.PHONY: all install notebook external robustness test clean app

all: notebook test

install:
	$(PYTHON) -m pip install -r requirements.txt

notebook:
	for nb in $(NB1) $(NB2) $(NB3) $(NB4); do \
		$(PYTHON) -m jupytext --to ipynb $$nb.py -o $$nb.ipynb && \
		$(PYTHON) -m jupyter nbconvert --to notebook --execute --inplace \
			--ExecutePreprocessor.timeout=3600 $$nb.ipynb || exit 1; \
	done

# Part 5 (new patients): first run scripts/fetch_external.py in an environment with
# requirements-external.txt; not part of `make all`.
external:
	$(PYTHON) -m jupytext --to ipynb $(NB5).py -o $(NB5).ipynb
	$(PYTHON) -m jupyter nbconvert --to notebook --execute --inplace $(NB5).ipynb

robustness:
	$(PYTHON) scripts/check_robustness.py

app:
	$(PYTHON) -m streamlit run app/streamlit_app.py

test:
	$(PYTHON) -m pytest -q tests

clean:
	rm -rf data build src/*.egg-info results/figures/*.png results/*.csv results/metrics*.json
