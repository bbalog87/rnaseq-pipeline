# Common tasks. Run from the repository folder, in the activated conda environment
# (conda activate rnaseq-pipeline), or use the sif-* targets (Apptainer).
VERSION := $(shell cat VERSION)
SIF     ?= rnaseq-pipeline-$(shell cat VERSION).sif
THREADS ?= 4

.PHONY: help check test validate public-data lint env sif sif-validate clean

help:            ## list the targets
	@grep -E '^[a-z-]+:.*##' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  make %-16s %s\n", $$1, $$2}'

check:           ## R packages and Quarto
	Rscript rnaseq_pipeline.R --check

test:            ## test suite (about 10 minutes)
	Rscript tests/run_tests.R

validate:        ## the three reference analyses, compared with the reference results
	Rscript tests/validate_install.R --threads $(THREADS) --outdir validation

public-data:     ## every test dataset with every method (9 runs) and method agreement
	Rscript tests/run_public_data.R --threads $(THREADS)

lint:            ## shellcheck of the shell scripts
	shellcheck hpc/*.sh container/rnaseq-pipeline

env:             ## create the conda environment from the lock file
	mamba create -y -n rnaseq-pipeline --file container/conda-linux-64.lock

sif:             ## build the Apptainer image (needs root or --fakeroot)
	sudo apptainer build $(SIF) container/apptainer.def

sif-validate:    ## validation inside the Apptainer image
	apptainer run $(SIF) validate --threads $(THREADS) --outdir validation_sif

clean:           ## remove test and validation output
	rm -rf validation validation_sif public_data_runs tests/test_results.csv
