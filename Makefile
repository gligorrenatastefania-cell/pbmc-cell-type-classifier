# Reproduce everything from scratch: `make all` (downloads ~420 MB of public data, about 1 hour on 4 CPUs).
PYTHON ?= python
NB1 = notebooks/pbmc_cell_types
NB2 = notebooks/02_improvements
NB3 = notebooks/03_harder_tests
NB4 = notebooks/04_better_labels_and_patients

NB5 = notebooks/05_external_patients

.PHONY: all install notebook external robustness robust-data robust receptors test clean app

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

# Disease-robust test (protocols/disease_robust_identity.md). First: pip install -r requirements-robust.txt
# About 20 GB of downloads, 30 GB of disk, 16 GB of memory, roughly half an hour on 4 CPUs after the downloads.
RAW ?= data/robust/raw
DEV ?= data/robust/development
FINAL ?= data/robust/final
export OPENBLAS_NUM_THREADS ?= 1
export OMP_NUM_THREADS ?= 1

robust-data:
	bash scripts/robust/fetch.sh $(RAW)
	mkdir -p $(DEV) $(FINAL)
	for n in hao3 ms pso1 pso5 covid; do $(PYTHON) scripts/robust/load_development.py $$n $(RAW) $(DEV) || exit 1; done
	for c in sepsis infection trisomy8; do $(PYTHON) scripts/robust/load_final.py $$c $(RAW) $(FINAL) || exit 1; done

robust:
	$(PYTHON) scripts/robust/train.py $(DEV)
	bash scripts/robust/compare.sh $(RAW) $(DEV) $(FINAL)

# Receptor test (protocols/receptor_validation.md), after robust-data (it needs the SingleR reference). About 6 GB of downloads, under an hour on 4 CPUs.
REC ?= data/receptors
COMPARED = $(RAW)/GSE107011_Processed_data_TPM.txt.gz data/pbmc10k_v3.h5 data/celltypist/data/models/Immune_All_Low.pkl
receptors:
	bash scripts/receptors/fetch.sh $(REC)/raw
	for c in oesophagus myeloma rag; do $(PYTHON) scripts/receptors/load.py $$c $(REC)/raw/$$c $(REC)/cells || exit 1; done
	for f in $(REC)/cells/*.h5ad; do $(PYTHON) scripts/robust/predict_all.py $(REC)/cells $$(basename $$f .h5ad) $(COMPARED) || exit 1; done
	$(PYTHON) scripts/receptors/score.py $(REC)/cells results/receptors/validation.json
	$(PYTHON) scripts/receptors/score.py $(REC)/cells results/receptors/validation_without_receptor_genes.json --masked
	$(PYTHON) scripts/receptors/discordant.py $(REC)/cells results/receptors/discordant.json

app:
	$(PYTHON) -m streamlit run app/streamlit_app.py

test:
	$(PYTHON) -m pytest -q tests

clean:
	rm -rf data build src/*.egg-info results/figures/*.png results/*.csv results/metrics*.json
