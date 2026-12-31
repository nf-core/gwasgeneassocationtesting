<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-gwasgeneassociationtesting_logo_dark.png">
    <img alt="nf-core/gwasgeneassociationtesting" src="docs/images/nf-core-gwasgeneassociationtesting_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/gwasgeneassociationtesting)
[![GitHub Actions CI Status](https://github.com/nf-core/gwasgeneassociationtesting/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/gwasgeneassociationtesting/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/gwasgeneassociationtesting/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/gwasgeneassociationtesting/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/gwasgeneassociationtesting/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.2-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.0.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.0.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/gwasgeneassociationtesting)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23gwasgeneassociationtesting-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/gwasgeneassociationtesting)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/gwasgeneassociationtesting** turns GWAS summary statistics into gene-level
association scores. It harmonises the input GWAS, assigns SNPs to genes using one or
more mapping strategies, scores genes with one or more statistical methods, and
compares those choices in an interactive Streamlit report (`report_app/`).

The point of the pipeline is that **mapping strategy and scoring method are
independent axes**: every scoring method consumes the same SNP-to-gene annotation and
emits the same MAGMA `.genes.out` format, so any combination is directly comparable —
and gene scores feed straight into downstream network analyses such as the
[diseasemodulediscovery](https://github.com/nf-core/diseasemodulediscovery) pipeline.

1. Harmonise GWAS summary statistics to a canonical `CHR:POS:REF:ALT`, p-value format
2. Assign SNPs to genes with any combination of:
   - **Positional** mapping (bp window around the gene)
   - **eQTL** mapping (tissue eQTLs)
   - **Hi-C** mapping (H-MAGMA style chromatin contacts)
   - **TOM / co-expression** mapping ([nMAGMA](https://doi.org/10.1093/bib/bbaa298): eQTL SNPs propagated across co-expressed genes)
3. Merge the mappings into one annotation per unique combination
4. Score genes with any combination of:
   - [**MAGMA**](https://ctg.cncr.nl/software/magma) (PCA regression)
   - [**PascalX**](https://github.com/BergmannLab/PascalX) (LD-aware p-value aggregation, optionally GPU-accelerated)
   - **mBAT-combo** (ACAT of fastBAT and mBAT; Bakshi et al., Sci Rep 2016; Li et al., Am J Hum Genet 2023; own Python implementation on custom SNP sets), and fastBAT / mBAT on their own
   - **SNP-p-value baselines** (mean-χ², Fisher, Šidák min-p, mean-p — several at once)
5. Compare everything in the Streamlit report; a [MultiQC](http://multiqc.info/) report records software versions and parameters

See [mapping strategies](docs/additional/mapping_strategies.md) and [scoring methods](docs/additional/scoring_methods.md)
for the samplesheet columns, the co-expression network step, how to enable several
baselines, and how to switch PascalX between its native window mode and the pipeline's
mapping mode.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

### Quick start

```bash
nextflow run nf-core/gwasgeneassociationtesting \
   -profile <conda/docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

On the cluster, the typical development command is:

```bash
nextflow run . \
    -profile conda,slurm \
    --input assets/samplesheet_test.csv \
    --outdir results \
    -resume \
    -c custom_nextflow.config
```

### Samplesheet

Each **row** is one (GWAS × mapping-strategy) combination. The same GWAS may appear on
several rows with different mapping columns filled in — that is how mapping strategies
are compared against each other. A strategy is enabled simply by filling in its columns
and skipped by leaving them empty. Rows sharing the same mapping parameters are
deduplicated internally (MD5 short ids), so an expensive mapping runs once and is reused.

Only `gwas_phenocode`, `gwas_file` and `num_samples` are required.

```csv title="samplesheet.csv"
gwas_phenocode,gwas_file,num_samples,pos_window_up,pos_window_down,eqtl_tissue_file,tom_expression_file,tom_beta
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.signif_variant_gene_pairs.txt.gz,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.signif_variant_gene_pairs.txt.gz,/data/GTEx_v8_Cortex_Expression.txt,24
```

| Column | Required | Enables | Description |
| --- | --- | --- | --- |
| `gwas_phenocode` | yes | — | Trait label; identifies the GWAS across rows and reports |
| `gwas_file` | yes | — | Path to the GWAS summary statistics |
| `num_samples` | yes | — | GWAS sample size, passed to the scoring tools |
| `pos_window_up` / `pos_window_down` | no | **Positional** | bp window up/downstream of the gene body |
| `eqtl_tissue_file` | no | **eQTL** | Tissue eQTL file (e.g. GTEx `signif_variant_gene_pairs`) |
| `eqtl_pval_thresh` / `eqtl_tss_thresh` | no | | Optional eQTL filters (p-value, distance to TSS) |
| `hic_path` | no | **Hi-C** | `.bedpe` of chromatin interactions (H-MAGMA style) |
| `hic_max_interaction_distance`, `min_hic_score`, `hic_promoter_upstream`, `hic_promoter_downstream`, `hic_resolution` | no | | Optional Hi-C parameters |
| `hic_anchor` | no | `--hic_anchor` (`promoter`) | Gene regions the other Hi-C anchor must overlap: `promoter`, `exon` or `both` (H-MAGMA uses `both`). Set it for all rows with `--hic_anchor`; the column overrides it per row. `assets/samplesheet_hic_anchor.csv` compares all three. |
| `tom_expression_file` | no | **TOM / co-expression** | Genes × samples expression matrix. **Requires `eqtl_tissue_file` on the same row** |
| `tom_threshold` | no | | Minimum topological overlap for a co-expressed pair (default 0.15) |
| `tom_beta` | no | | WGCNA soft-thresholding power; chosen automatically when empty |

Ready-made example: [`assets/samplesheet_test.csv`](assets/samplesheet_test.csv), used by `-profile test`: AFib
SNPs of 100 sampled genes, one row with positional 10 kb, eQTL, Hi-C and TOM merged and one positional-only row.
Its files are on the `gwasgeneassociationtesting` branch of
[nf-core/test-datasets](https://github.com/nf-core/test-datasets/tree/gwasgeneassociationtesting), whose README
describes their sources and how they were made.

### SNP-to-gene mapping strategies

All enabled strategies are unioned into one annotation per unique combination, which
every scoring method then consumes.

| Strategy | What it assigns |
| --- | --- |
| Positional | SNPs within a bp window around the gene |
| eQTL | SNPs that are significant eQTLs of the gene |
| Hi-C | SNPs in regulatory elements contacting the gene's promoter |
| **TOM (nMAGMA)** | **eQTL SNPs propagated across strongly co-expressed genes** |

The TOM step implements the co-expression half of
[nMAGMA](https://doi.org/10.1093/bib/bbaa298): a WGCNA topological overlap matrix is
built from a tissue expression matrix, and for every gene pair above `tom_threshold`
**both genes receive the union of both genes' eQTL SNPs** — so a gene with no eQTLs of
its own inherits its co-expressed partner's. The implementation reproduces the original
R/WGCNA code exactly (identical gene pairs, TOM correlation 1.0).

TOM-specific parameters: `--tom_threshold` (0.15), `--tom_cut_height` (110000),
`--tom_rsquared_cut` (0.85), `--tom_variance_quantile` (0.8).

### Gene-scoring methods

Enable any combination — each result is reported as its own tool and compared in the
Streamlit report.

```bash
--run_magma                       # MAGMA (default: on)
--run_pascalx                     # PascalX
--run_mbat_combo                  # mBAT-combo (fastBAT + mBAT, ACAT)
--run_fastbat                     # fastBAT, one part of mBAT-combo (from the same task)
--run_mbat                        # mBAT, the other part of mBAT-combo (from the same task)
--baseline_methods meanchi2         # SNP-p-value baselines (one or more, comma-separated)
```

#### Baselines — several at once

`--baseline_methods` takes a comma-separated list; **each method runs separately and is
reported as its own tool** (`baseline-<method>`):

```bash
--baseline_methods 'meanchi2,fisher,minp'
```

| Value | Statistic |
| --- | --- |
| `meanchi2` (default) | MAGMA-lite: sum of per-SNP χ², no LD correction |
| `fisher` | Fisher's combined test |
| `minp` | Šidák-corrected minimum p-value |
| `meanp` | Naive mean of raw p-values |

#### PascalX: native vs mapping mode

```bash
--pascalx_mode mapping   # default — score the pipeline's merged .annot
--pascalx_mode native    # PascalX's own positional-window assignment
```

- **`mapping`** gives PascalX the SNP sets MAGMA and mBAT-combo receive, without SNPs on another chromosome than the gene (PascalX computes LD per chromosome; they are counted in `pascalx/<id>.trans_snps.tsv`)
  (positional + eQTL + Hi-C + TOM), so the tools are comparable on the same cis SNPs.
- **`native`** lets PascalX do its own windowing, using each row's `pos_window_up`. Only
  window-only rows are scored in this mode, because PascalX's window logic cannot
  express eQTL or Hi-C links.

Both modes produce identical scores when the window definitions match (Pearson r = 1.0).

Add `--pascalx_gpu` to move PascalX's per-gene linear algebra onto the GPU via cupy. The
process declares `accelerator = 1`, which cloud/Kubernetes executors honour; **Nextflow's
SLURM executor ignores it**, so on SLURM the GPU partition and `--gres=gpu:1` must come
from your cluster config (see the `PASCALX` block in `custom_nextflow.config`). Requires a
CUDA-capable node and cupy in the PascalX environment.

#### MAGMA / PascalX truncation settings

Both truncate the eigen-decomposition of the per-gene SNP correlation matrix, but feed
the result into different statistics, so each keeps its own native default:
`--magma_prune` (unset, i.e. MAGMA's own default; max 0.9999) and `--pascalx_varcutoff` (0.99).

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For the full picture — how each mapping works, the co-expression network step in detail,
and the expression-matrix format — see
**[mapping strategies](docs/additional/mapping_strategies.md)** and **[scoring methods](docs/additional/scoring_methods.md)**,
plus the [usage documentation](docs/usage.md) and the
[parameter documentation](https://nf-co.re/gwasgeneassociationtesting/parameters).

## Pipeline output

Results are written to `--outdir`, one subdirectory per step:

| Directory | Contents |
| --- | --- |
| `snp2gene_positional/`, `snp2gene_eqtl/`, `snp2gene_hic/` | Per-strategy SNP-to-gene pickles + a manifest of the parameters behind each id; `snp2gene_hic/` also the Hi-C regions linked to each gene (`<id>.regions.tsv`) |
| `snp2gene_tom_network/` | Co-expressed gene pairs (`<id>.signifgenepairs.txt`), the scale-free-topology fit table (`<id>.sft.tsv`, when beta is auto-selected) and `tom_manifest.csv` |
| `snp2gene_tom/` | The propagated TOM annotation pickle (`tommap_<id>.pkl`) |
| `snp2gene_merge/` | The merged `<mapping_id>.annot` per unique mapping combination, plus `merged_mappings_manifest.csv` linking each mapping id back to its component strategies |
| `magma/`, `pascalx/`, `mean_snp_pvalue/`, `mbat_combo_output_converter/`, `vegas2_output_converter/` | Gene scores as `<tool>_<hash>.genes.out`, all in the MAGMA column layout (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`) |
| `mbat_combo/`, `fastbat/`, `mbat/`, `vegas2/` | Original output of mBAT-combo / fastBAT / mBAT (`.gene.assoc.mbat`, `.gene_status.tsv`) and VEGAS2 |
| `summaries/` | Per-result top-gene tables and headline statistics |
| `pascalx_mbat_combo_report_mapping_converter/`, `report_gene_info/`, `pascalx_compile/` | Derived reference data (gene annotation, gene types and exons from the GTF; the compiled PascalX). The converted PascalX panel stays in `work/` and can be reused with `--pascalx_refpanel_dir` |
| `report_data/` | Parquet bundle for the Streamlit report (`report_app/`) |
| `multiqc/` | nf-core default MultiQC report (software versions, parameters, methods) |
| `pipeline_info/` | Execution reports, software versions |

Gene-score files share a `<hash>` across tools for the same (trait × mapping)
combination, which is how the report lines results up.

Because every method emits the same `.genes.out` format, the outputs feed directly into
downstream gene-level analyses such as the
[diseasemodulediscovery](https://github.com/nf-core/diseasemodulediscovery) pipeline.

## Credits

nf-core/gwasgeneassociationtesting was originally written by Lis Arend.

We thank the following people for their extensive assistance in the development of this pipeline:

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#gwasgeneassociationtesting` channel](https://nfcore.slack.com/channels/gwasgeneassociationtesting) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use nf-core/gwasgeneassociationtesting for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

nextflow run . -profile conda,slurm --input assets/samplesheet_test.csv --outdir results -resume -c '/nfs/home/students/l.sima/code/nf-core-gwasgeneassociationtesting/custom_nextflow.config'
