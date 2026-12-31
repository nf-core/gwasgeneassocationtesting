# nf-core/gwasgeneassociationtesting: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/gwasgeneassociationtesting/usage](https://nf-co.re/gwasgeneassociationtesting/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The pipeline takes GWAS summary statistics and computes gene-level association scores:

1. it converts the GWAS files into the input format of each scoring tool;
2. it assigns SNPs to genes with one or more mappings (positional, eQTL, Hi-C, TOM);
3. it scores the genes with one or more methods (MAGMA, PascalX, mBAT-combo, VEGAS2, baselines);
4. it compares everything in an interactive report (MultiQC only records software versions and parameters).

The pipeline is meant to work with little effort. Every adjustable value has a sensible default, and only the points under **Required** have to be provided.

| Label | Meaning |
|---|---|
| **Required** | The pipeline, or the step concerned, does not run without it. It stops with a `FATAL` message. |
| **Recommended** | The default or the tested choice. Change it only for a reason. |
| **Optional** | Additional features or fine-tuning. |

Further pages:

- [mapping_strategies.md](additional/mapping_strategies.md): the SNP-to-gene mappings;
- [scoring_methods.md](additional/scoring_methods.md): the gene-scoring methods;
- [validation.md](additional/validation.md): validation;
- [resources_and_troubleshooting.md](additional/resources_and_troubleshooting.md): resources and known problems.

## Requirements

### Required for every run

| What | Parameter / column | Notes |
|---|---|---|
| Samplesheet | `--input` | See below. |
| Output directory | `--outdir` | |
| Reference panel (PLINK) | `--bfile_prefix` | The panel's path without extension, e.g. `/data/1000G/EUR` for `EUR.bed/.bim/.fam` (a URL works too, as in `-profile test`; a trailing `.bed` is accepted). Its `.bim` gives the SNP ids and alleles of the reference: every GWAS and eQTL variant is matched against it. The `.bed/.bim/.fam` trio gives the LD for MAGMA, PascalX, mBAT-combo and VEGAS2. Its SNP ids must be unique: MBAT_COMBO_GWAS_CONVERTER / MBAT_COMBO stop on an id that names two variants. Replaces `--bfile_dir` (until 2026-12-25 a folder with exactly one trio; the parameter now stops the run with a message). |
| Gene annotation (GTF) | `--gtf_file` | GENCODE v19 (hg19). The pipeline builds `gene_annotation.tsv` from it (autosomes only). |
| A gene-scoring method | `--run_magma` (on by default) | At least one method must be on. |
| MAGMA binary | `bin/magma` on `PATH` | MAGMA is licensed and not in a container. It is also needed for meta rows when `--run_magma false`. |

Optional: the samplesheet column `score_genes` scores only the listed genes in that row (see [Samplesheet input](#samplesheet-input)). It replaces the parameter `--score_genes` (until 2026-12-01 one list for the whole run; the parameter now stops the run with a message).

On the exbio cluster, `custom_nextflow.config` sets the reference paths. It also sets the column indexes for GTEx and the prebuilt environments.

**GWAS columns** are found by header name (e.g. `CHR`/`hg19chr`, `BP`/`POS`/`POS_GRCh37`, `A1`/`A2`/`EA`/`NEA`, `P`/`Pval`/`Pvalue`; lists in `bin/snp_matching.py` and `bin/mbat_combo_gwas_converter.py`). `--chr_col`, `--pos_col`, `--ref_col`, `--alt_col`, `--norm_pval_col` and `--ma_*_col` are **1-based** and only a fallback for headers that are not recognised; they apply to every GWAS of the run. The run stops with a message naming the parameter when a column is neither recognised nor set, when two columns fit the same field (e.g. `POS` and `BP`; then the index picks one), or when one column would serve two fields. Since 2026-11-16 the defaults (all unset) work; before, an unset index crashed the GWAS conversion (code review C5).

**eQTL columns** (`--gene_id_col`, `--var_id_col`, `--eqtl_pval_col`, `--tss_dist_col`) are **0-based**. Unlike the GWAS columns, a set index wins over the header. Unset ones are found by name (`gene_id`, `variant_id`, `tss_distance`); GTEx lists several p values (`pval_nominal`, `pval_beta`), so with `eqtl_pval_thresh` set, `--eqtl_pval_col` must be given (the cluster config uses 11 = `pval_beta`).

**Invalid GWAS rows** (2026-11-16, code review H4 / A-H1): The GWAS converters (MAGMA_PASCALX_BASELINE_GWAS_CONVERTER, VEGAS2_GWAS_CONVERTER, MBAT_COMBO_GWAS_CONVERTER) drop rows with impossible values (p not in [0, 1], non-numeric or non-whole positions, infinite effects, SE ≤ 0, OR ≤ 0, frequency outside [0, 1]) and log the count per reason. More than `--gwas_max_invalid_fraction` (default 0.01) invalid rows stop the task: then the file is broken or a column was misread. Missing values (`NA`, empty) are dropped and reported but do not count. p = 0 is kept (an underflow, not an error).

### Required for single steps

| Step | Required |
|---|---|
| eQTL mapping | for GTEx v8 (hg38) `--gtex_lookup_table`; with `eqtl_pval_thresh` on GTEx files `--eqtl_pval_col` (see below) |
| TOM mapping | `eqtl_tissue_file` in the same row; either `tom_expression_file` or `tom_pairs_file`, not both |
| PascalX | `--run_pascalx` (the pipeline builds PascalX itself); for `--pascalx_gpu`, a CUDA node |
| mBAT-combo, fastBAT, mBAT | `--run_mbat_combo`, `--run_fastbat`, `--run_mbat` (any combination; one MBAT_COMBO task computes all three); a raw GWAS with effect allele, other allele, beta (or OR), SE and p |
| VEGAS2 | `--run_vegas2`; scores only window-only rows (no eQTL, Hi-C or TOM), and in those `pos_window_up` must equal `pos_window_down`, otherwise the run stops. Other rows are left to the other methods ([details](additional/scoring_methods.md#vegas2)) |
| Meta-analysis (several GWAS per row) | MAGMA (GENE_META uses `magma --meta`) |

### Recommended

| Setting | Recommendation | Reason |
|---|---|---|
| Positional window | 0 kb / 0 kb | Standard for MAGMA and nMAGMA; larger windows bring in neighbouring signal |
| `tom_beta` | leave empty (automatic); set it only where the pipeline stops | See [mapping_strategies.md](additional/mapping_strategies.md#soft-thresholding-power-tom_beta) |
| `--pascalx_mode` | `mapping` | The same SNP sets as MAGMA and mBAT, except SNPs on another chromosome than the gene (PascalX is cis only, [details](additional/scoring_methods.md#which-genes-each-method-scores)) |
| `--pascalx_maf` | 0.05 | Lower values make the scores unstable ([benchmark](additional/scoring_methods.md#pascalx-maf-benchmark)) |
| Comparing methods | on the gene intersection only | The methods score different genes ([details](additional/scoring_methods.md#which-genes-each-method-scores)) |
| Parameters | through `-params-file` | Booleans on the command line fail in nf-schema |

## Samplesheet input

You need a samplesheet that describes each GWAS and the SNP-to-gene mappings to run on it. Pass its location with:

```bash
--input '[path to samplesheet file]'
```

Each **row** is one combination of GWAS × mapping.

- **Comparing mappings:** the same GWAS can appear in several rows with different mapping columns. That is how mappings are compared.
- **Switching a mapping on:** fill in its columns. Leave them empty to skip it.
- **Reuse:** rows with the same mapping parameters share one mapping, which is computed once.

```csv title="samplesheet.csv"
gwas_phenocode,gwas_file,num_samples,pos_window_up,pos_window_down,eqtl_tissue_file,tom_expression_file,tom_beta
atrial_fibrillation,/data/afib.tbl,1030836,0,0,,,
atrial_fibrillation_eqtl,/data/afib.tbl,1030836,0,0,/data/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz,,
atrial_fibrillation_eqtl_tom,/data/afib.tbl,1030836,0,0,/data/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz,/data/GTEx_v8_Cortex_Expression.txt,18
```

| Column | Required | Description |
| --- | --- | --- |
| `gwas_phenocode` | **yes** | Name of the row; identifies the analysis in all reports. Letters, digits, `.`, `_` and `-` only (it names output folders and CSV fields). |
| `gwas_file` | **yes** | Path to the GWAS summary statistics, or a list of files for a meta-analysis (see below). |
| `num_samples` | **yes** | GWAS sample size (N), passed to the gene-scoring methods. A list needs one value per file. |
| `gwas_label` | no | Name of the GWAS in the report. Every row of one GWAS must use the same label. Defaults to the file name. |
| `pos_window_up` / `pos_window_down` | no | Turns on **positional** mapping: the window in bp upstream and downstream of the gene. Give both (0 for no extension); one alone stops the run. |
| `eqtl_tissue_file` | no | Turns on **eQTL** mapping, e.g. GTEx `signif_variant_gene_pairs`. GTEx v8 needs `--gtex_lookup_table`. |
| `eqtl_pval_thresh` / `eqtl_tss_thresh` | no | eQTL filters (p-value, distance to the TSS). The TSS filter uses the absolute distance, so it applies up- and downstream (since 2026-11-16; before, every upstream eQTL passed). |
| `hic_path` | no | Turns on **Hi-C** mapping: chromatin contacts as `.bedpe`, `.bedpe.gz`, `.cool` or `.mcool` (other suffixes are rejected). |
| `hic_max_interaction_distance`, `min_hic_score`, `hic_promoter_upstream`, `hic_promoter_downstream`, `hic_resolution` | no | Hi-C parameters. `hic_max_interaction_distance` limits the span of a contact (outer edge to outer edge, independent of the anchor order) and drops contacts between chromosomes; unset keeps all ([mapping_strategies.md](additional/mapping_strategies.md#hi-c)). |
| `hic_anchor` | no | `promoter` (default, 2 kb upstream of each TSS), `exon` or `both` (as in H-MAGMA). Empty rows use `--hic_anchor`. Rows that differ only here are separate mappings and can be compared in one run (`assets/samplesheet_hic_anchor.csv`). |
| `tom_expression_file` | no | Turns on the **TOM / nMAGMA** mapping: an expression matrix (genes × samples, all genes). **Requires `eqtl_tissue_file`.** |
| `tom_pairs_file` | no | A finished co-expression network instead of `tom_expression_file` (`gene1_name`, `gene2_name`, `tom_val`). |
| `tom_threshold` | no | Minimum TOM for a pair (default `--tom_threshold`, 0.15). |
| `tom_beta` | no | WGCNA power; chosen automatically when empty. |
| `score_genes` | no | Gene list of the row: only these genes are scored. Text file, one Ensembl gene ID per line (version suffix ignored, `#` lines skipped). The mappings still use the full GTF, so eQTL, Hi-C and TOM links of these genes are complete; the filter is applied when the mappings are merged (MAGMA, baselines, mBAT-combo) and to the gene lists of PascalX and VEGAS2. Rows that differ only in the list are separate mappings (own `merge_` id; the report adds the list name to their label). The test profiles use it to score only the genes their GWAS was sampled from (`genes100.txt`, `genes1000.txt`, `genes10000.txt`). Before 2026-12-01 this was the run-wide parameter `--score_genes`. |

GWAS and eQTL variants are matched to the panel (`<bfile_prefix>.bim`, or `--bim_file`) by chromosome, position and allele pair, so the allele order in the input files does not matter.

### Samplesheet check

Before the first task, `checkSamplesheet()` stops with `FATAL: the samplesheet is inconsistent` when:

1. several rows with the same phenocode, sample sizes and mapping point to different GWAS files (the report keys results by trait, tool and mapping);
2. one set of files carries several `gwas_label`s;
3. one `gwas_label` is used for several sets of files;
4. one id stands for two different settings (a hash collision, see [Analysis ids](#analysis-ids)).

Rows that are exact duplicates only produce a warning and run once. Further checks, per row, stop with `FATAL` when:

- the number of files and the number of `num_samples` values differ;
- a value of `num_samples` is not a positive integer;
- a meta row lists the same GWAS file twice (it would count the study twice);
- only one of `pos_window_up` / `pos_window_down` is set;
- the row has no mapping at all (no window, no eQTL file, no Hi-C file);
- a TOM row has no eQTL file, or sets both `tom_expression_file` and `tom_pairs_file`;
- with `--run_vegas2` or `--pascalx_mode native`, a window-only row sets different `pos_window_up` and `pos_window_down` (both tools take one symmetric window).

Settings without their mapping only **warn** and are ignored: `eqtl_pval_thresh` / `eqtl_tss_thresh` without `eqtl_tissue_file`, Hi-C settings without `hic_path`, `tom_threshold` / `tom_beta` without a TOM file or with a given `tom_pairs_file` (2026-11-16, code review M5 / H16; before, all of these were silently ignored or failed late in SNP2GENE_MERGE).

**Recommended:** check the samplesheet by hand before every run as well. The automatic check finds contradictions between rows, but it does not check whether a value is correct, for example whether `num_samples` is the right N.

Why the check exists: on 2026-11-11, single-GWAS rows carried the file list of the meta row by mistake. Their ids collided, and the run crashed only after days, in BUILD_REPORT_DATA (`unhashable type: 'Series'`).

### Analysis ids

Every step gets an id `<step>_<12 hex digits>` (`pos_`, `eqtl_`, `hic_`, `tom_`, `tommap_`, `merge_`, `magma_`, `ma_`; the scoring tools replace `magma_` by their prefix). Equal id = equal step, computed once and reused by `-resume`.

The hex digits are the start of the MD5 of the step's **signature**: every setting by name, empty ones written as `<none>`, input files by their full path (`sigOf()` / `sigId()` in `subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline/main.nf`). Examples:

| Id | Signature |
|---|---|
| `eqtl_` | `file=<path>\|pval=<value>\|tss=<value>` |
| `hic_` | file, max distance, score, promoter up/down, resolution, anchor (`promoter` written out) |
| `merge_` | the `pos_` / `eqtl_` / `hic_` / `tommap_` ids (`SKIP_*` when unused), plus the path of the `score_genes` list when the row sets one (rows without a list keep their earlier id) |
| `magma_` | phenocode, all GWAS paths, all sample sizes, `merge_` id |
| meta part | `part=meta`, GWAS path, sample size, `merge_` id |
| `ma_` | GWAS key (name + hash of its path), sample size |

**New scheme since 2026-11-16 (code review C3, C4, A-M5; decision E2 (b)).** The old ids hashed only file *names*, dropped empty fields and used 6 hex digits: `/a/tissue.tsv` and `/b/tissue.tsv` got the same eQTL id, and so did "p threshold 1" and "TSS threshold 1"; meta parts of different studies with the same phenocode, N and mapping shared an id. No shipped samplesheet was affected, but every id changed, so **the first run after the change recomputes everything** (`-resume` finds no old task) and the result files have new names. A clash that is still possible (12 digits = 48 bits) stops the run in `checkSamplesheet()`.

### Meta-analysis of several GWAS

A row can list several GWAS files, with one sample size per file in the same order:

```csv title="samplesheet.csv"
gwas_phenocode,gwas_label,gwas_file,num_samples,pos_window_up,pos_window_down
PGC_meta_Positional,PGC1+PGC2,"[/data/pgc1.txt.gz,/data/pgc2.gz]","[32143,82315]",0,0
```

Lists in square brackets need quotes in a CSV. Alternatively `/data/pgc1.txt.gz;/data/pgc2.gz` and `32143;82315` work without them.

**How the results are combined:**

- Each GWAS is scored with the row's mapping by every enabled method.
- Per method, `magma --meta genes=` combines the results: per gene, a Z weighted by sample size (`sum sqrt(N_i) Z_i / sqrt(sum N_i)`).
- **MAGMA must be available for this even if another method is chosen.**
- If a single-GWAS row already scores the same file with the same N and mapping, its result is reused.

**Required: the GWAS must not share samples.** `magma --meta` assumes independent studies; overlapping samples
count twice and make the meta p values too small. The pipeline cannot detect this. **The example above
overlaps:** PGC2 (`daner_PGC_SCZ52_0513a`, 35,476 cases / 46,839 controls) contains the PGC1 + Sweden samples
(`scz.swe.pgc1.results.v3`, 32,143). Check (2026-11-16, chr 1–5, 2,891,807 shared non-palindromic SNPs, z =
ln(OR)/SE, alleles aligned): Pearson r of the SNP z values 0.665 over all SNPs, 0.327 over SNPs with p > 0.2 in
both (truncation shrinks r); for fully nested samples r ≈ √(32,143 / 82,315) = 0.62 is expected, for independent
samples ≈ 0. So the `PGC_meta_*` rows of `assets/samplesheet_full.csv` are a technical test of GENE_META (and the
nMAGMA paper's setup), not independent evidence; use PGC2 alone for SCZ results. To check two GWAS yourself:
correlate their z values on SNPs without signal, or use the LDSC cross-trait intercept.

**`NSNPS` and `NPARAM` in the meta output:** MAGMA requires positive values for both. A 0 in the input is therefore replaced by 1 in temporary copies, so these two columns in the meta output are not measured values. The source results stay unchanged.

**In the reports** the row appears as one GWAS (`gwas_label`; by default the file names joined with `+`).

**Recommended:** the single-GWAS rows of a meta-analysis carry only their own file and their own N, never the list of the meta row.

## Interactive report

The pipeline writes `<outdir>/report_data/`, a compact
Parquet bundle that the Streamlit app in `report_app/` opens. The app compares runs
across tissues, mappings, methods and GWAS (UpSet plots, overlap and correlation
heatmaps, Z-score scatter, top-k agreement), shows gene-level Manhattan and QQ plots, and
looks up single genes across every run.

Install the app's dependencies once (`pip install -r report_app/requirements.txt`, or use a
conda env with the same packages). Then start it on a compute node and open it through an
SSH tunnel:

```bash
srun --partition=exbio-cpu --cpus-per-task=2 --mem=8G --pty \
    streamlit run report_app/app.py --server.port 8501 -- --data results/report_data
# on your laptop, then open http://localhost:8501
ssh -L 8501:<compute-node>:8501 <user>@<login-host>
```

The sidebar switch *Protein-coding genes only* restricts every page to protein-coding
genes (as the nMAGMA paper does): gene p-values stay the same, while the Bonferroni
threshold and all per-run statistics are recomputed over the coding genes.

The app finds its data from `--data <report_data folder>` or `--data-zip <data.zip>`,
the `GWAS_REPORT_DATA` environment variable,
`st.secrets["data_dir"]`, or a `report_data/` folder in the working directory. It also
accepts an uploaded `.zip` of `report_data/`, so you can host it (e.g. on Streamlit
Community Cloud with `report_app/app.py` as the entry point) without putting data in the
repository.

| Parameter | Default | Description |
| --- | --- | --- |
| `--skip_streamlit_report` | `false` | Do not build `report_data/`. |
| `--report_snp_lists` | `false` | Also store every gene–SNP pair, which shows SNP lists in the gene lookup. Adds several hundred MB. |
| `--report_workers` | `0` (= task CPUs) | Parallel processes in BUILD_REPORT_DATA, one per `.annot` file. Lower it if the task runs out of memory. |
| `--report_tissue_map` | `assets/report_tissue_map.yml` | YAML that groups tissue names from eQTL and Hi-C sources (e.g. `Brain_Cortex` and `Dorsolateral_Prefrontal_Cortex` → `Cortex`). |

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/gwasgeneassociationtesting --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/gwasgeneassociationtesting -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/gwasgeneassociationtesting
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/gwasgeneassociationtesting releases page](https://github.com/nf-core/gwasgeneassociationtesting/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, in the software versions of the MultiQC report.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
