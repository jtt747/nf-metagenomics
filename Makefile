SHELL := /bin/bash

.PHONY: test test-docker run-conda lint demo clean docs

TIMESTAMP := $(shell date +%Y%m%d-%H%M%S)
RUN_DIR ?= $(PWD)/runs/$(TIMESTAMP)
FASTQ_DIR ?= $(PWD)/assets/test
MODE ?= woltka

test:
	mkdir -p $(RUN_DIR)/logs $(RUN_DIR)/results
    (NXF_WORK=$(RUN_DIR)/work nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile test,local -stub-run \
        --analysis_method woltka --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results) || \
    (NXF_WORK=$(RUN_DIR)/work /usr/local/bin/nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile test,local -stub-run \
        --analysis_method woltka --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results)

test-docker:
	mkdir -p $(RUN_DIR)/logs $(RUN_DIR)/results
    (NXF_WORK=$(RUN_DIR)/work nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile test,docker -stub-run \
        --analysis_method woltka --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results) || \
    (NXF_WORK=$(RUN_DIR)/work /usr/local/bin/nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile test,docker -stub-run \
        --analysis_method woltka --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results)

run-conda:
	mkdir -p $(RUN_DIR)/logs $(RUN_DIR)/results
    (NXF_WORK=$(RUN_DIR)/work nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile conda \
        --analysis_method $(MODE) --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results) || \
    (NXF_WORK=$(RUN_DIR)/work /usr/local/bin/nextflow -log $(RUN_DIR)/logs/nextflow.log run nextflow_scripts/metagenomics_pipeline.nf -profile conda \
        --analysis_method $(MODE) --fastq_dir $(FASTQ_DIR) --outdir $(RUN_DIR)/results)

lint:
	python3 -m pip install --quiet yamllint || true
	yamllint -s . || true

demo:
	mkdir -p assets/test
	for s in A B C; do \
	  gzip -c /dev/null > assets/test/sample$$s\_R1.fastq.gz; \
	  gzip -c /dev/null > assets/test/sample$$s\_R2.fastq.gz; \
	done
	@echo "Test dataset with 3 paired samples written to assets/test"

clean:
	rm -rf .nextflow* work .test_results results pipeline_info runs

docs:
	echo "Generate docs via README.md and QUICK_START.md"

