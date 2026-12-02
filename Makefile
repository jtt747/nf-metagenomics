SHELL := /bin/bash

.PHONY: help test test-strainphlan test-strainphlan-python run-conda lint demo clean

NEXTFLOW ?= $(shell command -v nextflow 2>/dev/null || echo /usr/local/bin/nextflow)
PIPELINE := nextflow_scripts/metagenomics_pipeline.nf
TIMESTAMP := $(shell date +%Y%m%d-%H%M%S)
RUN_DIR ?= $(PWD)/runs/$(TIMESTAMP)
FASTQ_DIR ?= $(PWD)/assets/test
MODE ?= woltka
PYTHON ?= python3

help:
	@echo "Local development targets:"
	@echo "  make demo       Create three empty paired samples under assets/test"
	@echo "  make test       Stub run: exercises the workflow without running any tools"
	@echo "  make run-conda  Real conda run (MODE=$(MODE), FASTQ_DIR=$(FASTQ_DIR))"
	@echo "  make test-strainphlan-python  Unit tests for nextflow_scripts/strainphlan/ (pytest)"
	@echo "  make test-strainphlan         Real strainphlan run on synthetic data (needs nf-woltka + mpa426 envs)"
	@echo "  make lint       Lint YAML files"
	@echo "  make clean      Remove work directories and results"
	@echo ""
	@echo "To run a real analysis on TSCC, copy a script from nextflow_scripts/submit/."
	@echo "See docs/USAGE.md."

demo:
	mkdir -p assets/test
	for s in A B C; do \
	  printf '' | gzip > assets/test/sample$$s\_R1.fastq.gz; \
	  printf '' | gzip > assets/test/sample$$s\_R2.fastq.gz; \
	done
	@echo "Test dataset with 3 paired samples written to assets/test"

test:
	mkdir -p $(RUN_DIR)/logs $(RUN_DIR)/results
	NXF_WORK=$(RUN_DIR)/work $(NEXTFLOW) -log $(RUN_DIR)/logs/nextflow.log run $(PIPELINE) \
	    -c conf/local.config -stub-run \
	    --analysis_method $(MODE) --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results \
	    --filter_script $(PWD)/nextflow_scripts/common/grch38-t2ty-phix-filter.sh

run-conda:
	mkdir -p $(RUN_DIR)/logs $(RUN_DIR)/results
	NXF_WORK=$(RUN_DIR)/work $(NEXTFLOW) -log $(RUN_DIR)/logs/nextflow.log run $(PIPELINE) \
	    -c conf/conda.config \
	    --analysis_method $(MODE) --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results \
	    --filter_script $(PWD)/nextflow_scripts/common/grch38-t2ty-phix-filter.sh

test-strainphlan-python:
	cd tests/strainphlan && $(PYTHON) -m pytest -q

test-strainphlan:
	NEXTFLOW=$(NEXTFLOW) bash tests/strainphlan/run_integration.sh $(PWD)/.test_strainphlan

lint:
	python3 -m pip install --quiet yamllint || true
	yamllint -s . || true

clean:
	rm -rf .nextflow* work .test_results results pipeline_info runs .test_strainphlan
