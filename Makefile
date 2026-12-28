# Reproduce everything from scratch: `make all` (downloads ~70 MB of public data).
PYTHON ?= python
NB = notebooks/pbmc_cell_types

.PHONY: all install notebook test clean

all: notebook test

install:
	$(PYTHON) -m pip install -r requirements.txt

notebook:
	$(PYTHON) -m jupytext --to ipynb $(NB).py -o $(NB).ipynb
	$(PYTHON) -m jupyter nbconvert --to notebook --execute --inplace \
		--ExecutePreprocessor.timeout=3600 $(NB).ipynb

test:
	$(PYTHON) -m pytest -q tests

clean:
	rm -rf data results/figures/*.png results/*.csv results/metrics.json
