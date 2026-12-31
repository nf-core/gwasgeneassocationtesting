# nf-core/gwasgeneassociationtesting: Output

## Introduction

This document describes the output produced by the pipeline. Results are compared in the interactive Streamlit report (`report_app/`), which reads the `report_data/` bundle.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.


## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/). Its results are written to the following directories (`<id>` is the first 12 hex digits of an MD5 over every setting of the step, see [usage.md](usage.md#analysis-ids)):

- [GWAS conversion, mappings and annotation](#normalization-mappings-and-annotation): `pascalx_mbat_combo_report_mapping_converter/`, `report_gene_info/`, `snp2gene_positional/`, `snp2gene_eqtl/`, `snp2gene_hic/`, `snp2gene_tom_network/`, `snp2gene_tom/`, `snp2gene_merge/`
- [Gene scores](#gene-scores): `magma/`, `mean_snp_pvalue/` (baselines), `pascalx/`, `mbat_combo/`, `fastbat/`, `mbat/` (original output) with `mbat_combo_output_converter/` (`.genes.out`), `vegas2/` (original output) with `vegas2_output_converter/` (`.genes.out`), plus the PascalX build and panel
- [Interactive report data](#interactive-report-data): a Parquet bundle for the Streamlit report in `report_app/`
- [MultiQC](#multiqc): the nf-core default report (software versions, parameters, methods)
- [Pipeline information](#pipeline-information): run time, resources and parameters of the run

### Normalization, mappings and annotation

| Directory | Contents |
|---|---|
| `magma_pascalx_baseline_gwas_converter/` | `<gwas_key>.pval` (SNP, P; SNP = reference panel id), one per GWAS: input of MAGMA, PascalX, the baselines and the report's SNP p-values |
| `vegas2_gwas_converter/` | `<gwas_key>.snpandp` (SNP P, no header), one per GWAS: input of VEGAS2 |
| `pascalx_mbat_combo_report_mapping_converter/` | `gene_annotation.tsv` (gene, chr, start, end, strand, symbol; autosomes) for PascalX, mBAT-combo and the report |
| `report_gene_info/` | `gene_types.tsv`, `gene_exons.tsv` (report only) |
| `snp2gene_positional/`, `snp2gene_eqtl/`, `snp2gene_hic/` | `pos_<id>.pkl`, `eqtl_<id>.pkl`, `hic_<id>.pkl`: SNP-to-gene assignment per mapping, plus a `*_manifest.csv` with its parameters. `snp2gene_hic/` also contains `hic_<id>.regions.tsv` (linked regions for the report, always written; in the bundle only with `--report_snp_lists`) |
| `snp2gene_tom_network/` | `tom_<id>.signifgenepairs.txt` (co-expressed pairs with TOM ≥ threshold), `tom_<id>.sft.tsv` (scale-free fit per power, for choosing `tom_beta`), `tom_manifest.csv` |
| `snp2gene_tom/` | `tommap_<id>.pkl`: eQTL SNPs propagated along the TOM pairs |
| `snp2gene_merge/` | `merge_<id>.annot`: the union of all mappings of a row in MAGMA `.annot` format; this is the input of every gene-scoring method. `merged_mappings_manifest.csv` lists the parameters |

### Gene scores

Every method writes the same columns as MAGMA's `.genes.out` (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`). Methods are therefore interchangeable downstream. Which genes each method scores is explained in [scoring_methods.md](additional/scoring_methods.md#which-genes-each-method-scores).

| Directory | Contents |
|---|---|
| `magma/` | `magma_<id>.genes.out` and `magma_analyses_manifest.csv`. One row per analysis, with trait, GWAS, N, mapping id and mapping parameters; this is the key to all ids |
| `mean_snp_pvalue/` | `baseline-<method>_<id>.genes.out` for each method of `--baseline_methods` (`meanchi2`, `fisher`, `minp`, `meanp`; same `<id>` as the MAGMA analysis). No LD correction, for comparison only ([scoring_methods.md](additional/scoring_methods.md)) |
| `pascalx/` | `pascalx_<id>.genes.out` (same `<id>` as the MAGMA analysis); `pascalx_<id>.trans_snps.tsv` (`GENE`, `NSNPS_MAPPED`, `NSNPS_TRANS`) for genes whose mapped SNPs include SNPs on another chromosome, which PascalX leaves out ([scoring_methods.md](additional/scoring_methods.md#pascalx-scores-cis-snps-only-code-review-c2-2026-11-16)) |
| `mbat_combo_gwas_converter/` | `ma_<id>.ma` (GCTA COJO input of MBAT_COMBO, one per GWAS × sample size) |
| `mbat_combo/`, `fastbat/`, `mbat/` | Original MBAT_COMBO output, in the folder of each reported tool (`--run_mbat_combo`, `--run_fastbat`, `--run_mbat`) and named after it (`mbat_combo_<id>.*`, `fastbat_<id>.*`, `mbat_<id>.*`). One MBAT_COMBO task computes all three tools, so these copies are the same file: `.gene.assoc.mbat` (all three p-values P_fastBAT, P_mBAT, P_mBATcombo with Chisq_fastBAT, Chisq_mBAT, No.SNPs, No.Eigenvalues, TopSNP) and `.gene_status.tsv` (every gene that was not scored, with `Status` skipped / failed and the reason) |
| `mbat_combo_output_converter/` | `mbat_combo_<id>.genes.out` (P = P_mBATcombo), `fastbat_<id>.genes.out` (P = P_fastBAT), `mbat_<id>.genes.out` (P = P_mBAT): the MAGMA layout, one file per reported tool |
| `vegas2_mapping_converter/` | Inputs of VEGAS2 (`--run_vegas2`, window-only rows): `vegas2_<id>.glist` (the genes of the GTF with at least one GWAS SNP in their window, chr 1–22), `vegas2_<id>.snplist` (the GWAS SNPs found in the panel) and `vegas2_<id>_ref.{bed,bim,fam}` (the panel reduced to those SNPs) |
| `vegas2/` | `vegas2_<id>.vegas2.out`: the original vegas2v2 output (`Chr Gene nSNPs nSims Start Stop Test Pvalue Best-SNP SNP-pvalue`). `vegas2_<id>.vegas2.failed_genes.tsv` (`CHR`, `GENE`, `START`, `STOP`, `NSNPS_WINDOW`) only when genes did not fit in the task memory ([details](additional/scoring_methods.md#vegas2-genes-that-do-not-fit-in-memory)) |
| `vegas2_output_converter/` | `vegas2_<id>.genes.out`: the MAGMA layout, with P from VEGAS2, `ZSTAT = -qnorm(P)` and `NSNPS = NPARAM` = the SNPs in the window |
| `pascalx_compile/` | The compiled PascalX (`pascalx_runtime/`). The converted reference panel (PASCALX_REFPANEL_CONVERTER) stays in `work/`; pass its `pascalx_refpanel/` directory with `--pascalx_refpanel_dir` to reuse it |

Meta rows (several GWAS) get their results from GENE_META (`magma --meta` over the per-GWAS results of the method), in the directory of the method, next to the single-GWAS results (baselines in `mean_snp_pvalue/`).

`NSNPS` / `NPARAM` do not mean the same in every method ([scoring_methods.md](additional/scoring_methods.md#which-genes-each-method-scores)); compare methods on `ZSTAT` / `P`.

### Interactive report data

<details markdown="1">
<summary>Output files</summary>

- `report_data/`
  - `runs.parquet`: one row per scoring run (method × GWAS × mapping) with its parameters, tissue, tissue group, headline statistics (genes scored, Bonferroni hits, minimum p, λ GC) and `sheet_row`, the samplesheet row of the run (the report's "Samplesheet" order; from `report_order.csv`, which the pipeline passes only to BUILD_REPORT_DATA).
  - `gene_scores.parquet`: every gene score of every run (gene, number of SNPs, Z, p).
  - `genes.parquet`: gene symbols and positions.
  - `mapping_stats.parquet`, `mapping_genes.parquet`: genes, SNPs and SNPs per gene for each mapping (`mapping_stats` also has `sheet_row`: the first samplesheet row using the mapping).
  - `mapping_overlap.parquet`: pairwise gene and SNP Jaccard overlap between mappings.
  - `gene_snps.parquet`: every gene–SNP pair, with the mapping source(s) that linked it (positional, eQTL, Hi-C, TOM); only with `--report_snp_lists`.
  - `snp_pvalues.parquet`: the GWAS p-value of every mapped SNP, per trait; only with `--report_snp_lists`.
  - `snp_positions.parquet`: chromosome and position of the mapped SNPs whose id holds no position (e.g. rsIDs; from `--bim_file`), so the locus plot can place them; only with `--report_snp_lists` and only when such SNPs exist.
  - `hic_regions.parquet`: the Hi-C regions each gene is linked to, per Hi-C mapping (the regulatory elements in the gene lookup's track plot); only with `--report_snp_lists`.
  - `meta.json`: bundle schema version, pipeline version and creation date.

</details>

Open it with `streamlit run report_app/app.py -- --data <outdir>/report_data` (see the
usage docs), or zip the folder and upload it in the app.



### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: one report with the software versions, the workflow parameters and the methods description.
  - `multiqc_data/`, `multiqc_plots/`.

</details>

[MultiQC](http://multiqc.info) writes the nf-core default report for traceability. Since 2026-11-16 the pipeline no longer writes its own MultiQC comparison reports (mapping overview, by_tool, by_mapping); mappings and methods are compared in the Streamlit report.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
