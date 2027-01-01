# nf-core/gwasgeneassociationtesting: Documentation

The documentation is split by topic. Each page marks what is **Required** (the step does not run without it), what is **Recommended** (the default or the tested choice) and what is **Optional**.

## Using the pipeline

- [Usage](usage.md): requirements, recommended settings, the samplesheet (columns, consistency check, meta-analysis), the interactive report, and running with Nextflow.
- [Output](output.md): the result directories and how to read them.

## Methods

- [Mapping strategies](additional/mapping_strategies.md): how SNPs are assigned to genes (positional, eQTL, Hi-C, TOM/nMAGMA), including the TOM soft-thresholding power.
- [Scoring methods](additional/scoring_methods.md): MAGMA, PascalX, mBAT-combo, VEGAS2 and the baselines. Covers requirements and parameters, the PascalX MAF benchmark, why the methods score different genes, and how well they agree.
- [PascalX and mBAT-combo internals](additional/pascalx_mbat_combo_internals.md): how the two methods work step by step (incl. the own fastBAT/mBAT implementation and the mBAT module structure per the nf-core specification), with the reasons behind the speedups.

## Quality and operations

- [Validation](additional/validation.md): what has been checked against the original tools, which changes alter results on purpose, and what is still open.
- [Resources and troubleshooting](additional/resources_and_troubleshooting.md): run time and memory per step, the cluster configuration, and known problems with their fixes.
- [Roadmap](additional/roadmap.md): planned work (containers, faster report build).

## For contributors

- [Contributing](CONTRIBUTING.md): nf-core contribution guidelines.
- [nf-core specifications](additional/nf_core_specifications.md): summary of the official nf-core specifications (MUST / SHOULD rules for pipelines, modules, subworkflows, configs, test data and reviews).
- New results from experiments, benchmarks or validations go into the page whose **topic** they belong to, with the date, the data set, the numbers and a recommendation. Do not create one page per experiment.

You can find more about installing, configuring and running nf-core pipelines on the website: [https://nf-co.re](https://nf-co.re)
