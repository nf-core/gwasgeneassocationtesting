# Gene-scoring methods

A gene-scoring method takes the SNP-level GWAS results of a gene's SNPs and turns them into one gene-level p-value.

All methods write the same MAGMA `.genes.out` columns (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`). Because of that, the report and GENE_META treat every method the same way. How SNPs are assigned to genes is described in [mapping_strategies.md](mapping_strategies.md).

Legend used in this file:

- **Required**: the method does not run without it.
- **Recommended**: the default or the tested choice.
- **Optional**: change it only for a specific reason.

## Overview

| Method | Switch (default) | Statistic | GWAS input | LD from |
|---|---|---|---|---|
| MAGMA | `--run_magma` (**on**) | PC regression, SNP-wise mean | SNP + P (MAGMA_PASCALX_BASELINE_GWAS_CONVERTER) | PLINK panel (`bfile_prefix`) |
| Baselines | `--baseline_methods` (**off**) | sum of χ², Fisher, Šidák min-p, mean p (tail-stable formulas since 2026-11-16, see [validation.md](validation.md#code-review-2026-11-step-1-2026-11-16)) | SNP + P (same converter) | none (SNPs treated as independent) |
| PascalX | `--run_pascalx` (**off**) | weighted χ² sum, weights from LD eigenvalues | SNP + P (same converter) | PascalX panel built from `bfile_prefix` |
| mBAT-combo | `--run_mbat_combo` (**off**) | ACAT(P_fastBAT, P_mBAT) | raw GWAS with beta/SE | PLINK panel (`bfile_prefix`) |
| fastBAT | `--run_fastbat` (**off**) | sum of the SNP χ², null distribution from the LD eigenvalues (LD pruned at r² > 0.9), exact p value | as mBAT-combo | as mBAT-combo |
| mBAT | `--run_mbat` (**off**) | z-scores projected on the top LD principal components (90 % of the variance), χ² with k df | as mBAT-combo | as mBAT-combo |
| VEGAS2 | `--run_vegas2` (**off**) | sum of the SNP χ² of all SNPs in the window (vegas2v2 `-top 100`), p value from simulations under the panel LD (up to 10⁶ by default) | SNP + P (VEGAS2_GWAS_CONVERTER) | PLINK panel (`bfile_prefix`), reduced to the GWAS SNPs |

Every method except VEGAS2 scores the same merged `.annot` of a row, so the methods are compared on identical SNP sets. PascalX does this only in its default `mapping` mode. VEGAS2 builds its own gene windows from the GTF (see [VEGAS2](#vegas2) below).

At least one method must be on, otherwise the pipeline stops (`FATAL: At least one gene-scoring method must be enabled`).

**fastBAT and mBAT as methods of their own** (added 2026-11-13):

- **Where they come from:** mBAT-combo is the ACAT combination of two gene tests. The MBAT_COMBO task always computes both of them. `--run_fastbat` and `--run_mbat` report each part as a method of its own. Any combination of the three switches is allowed.
- **Cost:** one MBAT_COMBO task per GWAS × mapping computes all three from one LD matrix per set. MBAT_COMBO_OUTPUT_CONVERTER only writes the chosen column as `.genes.out` (`mbat_combo_output_converter.py --p-column P_mBATcombo`, `P_fastBAT` or `P_mBAT`), so a reported part costs no extra LD work. Since 2026-11-14 fastBAT is computed in `bin/mbat_combo.py` too; GCTA is no longer used.
- **Ids and cache:** the MBAT_COMBO id stays `mbat_combo_<hash>` whichever parts are reported, so `-resume` reuses existing tasks. The tools are `mbat_combo_<hash>` (label mBAT-combo), `fastbat_<hash>` (label fastBAT) and `mbat_<hash>` (label mBAT), each with the original MBAT_COMBO output in its own folder (`mbat_combo/`, `fastbat/`, `mbat/`) and its `.genes.out` in `mbat_combo_output_converter/`. The tool is the part of an id before the last `_` (the 12-character hash has none). Until 2026-11 mBAT-combo was `mbat_` and mBAT `mbat-only_`.
- **What they show:**
  - fastBAT is strong when many SNPs carry effects in the same direction. It is the same kind of statistic as MAGMA's SNP-wise mean, PascalX's sum and the `meanchi2` baseline (which has no LD correction).
  - mBAT also detects "masking", i.e. effects of opposite sign at SNPs in LD that cancel in a sum. A gene found by mBAT but not by fastBAT is a masking candidate.
- **Gene set:** the same genes as mBAT-combo (see below).
- **Recommendation:** optional. They are useful to see which part drives an mBAT-combo hit. fastBAT will largely duplicate PascalX and MAGMA.

### VEGAS2

- **What it is:** the published VEGAS2 script (`bin/vegas2v2`, Perl and R, GPLv3), run as it is. Its default test sums the χ² of all SNPs in the gene's window and gets the p value from simulations of the SNP statistics under the LD of the panel.
- **Which rows:** only **window-only** rows (positional mapping without eQTL, Hi-C or TOM), with a **symmetric** window. vegas2v2 ignores strand and takes one window for both sides, so the pipeline passes `pos_window_up` as `-upper` and `-lower`. A window-only row with `pos_window_up` ≠ `pos_window_down` stops the run (`FATAL: Row '…': --run_vegas2 scores a symmetric window`). Other rows are skipped by VEGAS2 and scored by the other methods as usual.
- **Own gene sets:** VEGAS2 does not read the merged `.annot`. VEGAS2_MAPPING_CONVERTER writes its gene list (`-glist`) from the GTF: genes on chr 1–22 with at least one GWAS SNP within ±window. The row's `score_genes` list applies as for the other methods. With the same window the SNP sets match MAGMA's positional mapping, but they are not taken from it.
- **Reduced panel:** vegas2v2 calls PLINK once per gene on the panel it is given. VEGAS2_MAPPING_CONVERTER therefore cuts the panel down to the GWAS SNPs first; with the full 1000G panel (~25 M variants) every call would re-read the whole `.bim`.
- **Output:** VEGAS2_OUTPUT_CONVERTER writes `vegas2_<id>.genes.out` with P from VEGAS2, `ZSTAT = -qnorm(P)` and `NSNPS = NPARAM` = the SNPs in the window; the original output stays in `vegas2/`. VEGAS2 results go into GENE_META (meta rows) and the report like every other method.
- **Recommendation:** optional. It is a slow, simulation-based reference for the positional rows; it uses only the p values, not the direction of the effects.

```mermaid
flowchart LR
    RAW(["Raw GWAS"]) --> NRM["MAGMA_PASCALX_BASELINE_GWAS_CONVERTER"] --> NORM[/"SNP · P"/]
    RAW --> MA["mbat_combo_gwas_converter.py<br/>(beta · SE · freq)"]
    RAW --> VG["VEGAS2_GWAS_CONVERTER<br/>(SNP · P)"]
    MAP["Mappings → SNP2GENE_MERGE"] --> ANNOT[/".annot<br/>gene → SNP set"/]
    NORM & ANNOT --> MAGMA & BASE["Baselines"] & PX["PascalX"]
    MA & ANNOT --> MB["mbat_combo.py<br/>fastBAT · mBAT · ACAT"]
    VG & GTF[/"GTF + window"/] --> VEGAS2["vegas2v2<br/>(window-only rows)"]
    MAGMA & BASE & PX & MB & VEGAS2 --> OUT[/"*.genes.out"/] --> META["GENE_META<br/>(meta rows)"] & REP["Report"]
```

## Requirements per method

| Method | Required | Notes |
|---|---|---|
| MAGMA | Licensed binary `bin/magma` on `PATH`; PLINK panel `--bfile_prefix` | MAGMA cannot go into a container, so `container = null` is set for MAGMA and GENE_META. **MAGMA is also required for meta rows** (several GWAS in one row), even when `--run_magma false`, because GENE_META uses `magma --meta`. |
| Baselines | – | `--baseline_methods 'meanchi2,fisher,minp'`. Each method runs as its own tool (`baseline-<method>`). |
| PascalX | `--bfile_prefix` | Nothing to install by hand. PASCALX_COMPILE builds the bundled PascalX v0.0.5 (`assets/pascalx-79ecec6.tar.gz`) in the module's conda environment. It applies the patch for non-rsID SNP ids along the way, because without it PascalX imports 0 SNPs. The panel is converted once (PASCALX_REFPANEL_CONVERTER) or reused from `--pascalx_refpanel_dir`. `docs/additional/pascalx_env_setup.sh` is only the old manual route. |
| mBAT-combo, fastBAT, mBAT | Raw GWAS with effect allele, other allele, beta (or OR) and SE; Python (numpy, scipy, pandas; module conda environments); `--bfile_prefix` | Columns are found by header name. `ma_*_col` are only fallbacks for headers that are not recognised, and they apply to every GWAS in the run. A missing allele frequency is taken from the panel. Since 2026-11-14 neither GCTA nor PLINK is needed. |
| VEGAS2 | `--bfile_prefix`; window-only rows with `pos_window_up` = `pos_window_down` | Nothing to install by hand: `vegas2v2` is bundled in `bin/`, and Perl, R (corpcor, mvtnorm) and PLINK 1.9 come from the module's conda environment. The VEGAS2 task uses the `process_xhigh` and `process_long` labels. |

## Parameters and recommendations

| Parameter | Default | Recommendation |
|---|---|---|
| `--magma_maf`, `--magma_prune` | unset (MAGMA's own defaults, as in the nMAGMA paper) | **Recommended:** leave unset. |
| `--pascalx_mode` | `mapping` | **Recommended:** `mapping`, so PascalX is directly comparable with the other methods. `native` uses PascalX's own window (the row's `pos_window_up`) and only scores rows that use positional windows alone. PascalX's window is symmetric, so a window-only row with `pos_window_up` ≠ `pos_window_down` stops the run in `native` mode (it would get ±up). |
| `--pascalx_maf` | 0.05 | **Recommended:** 0.05. If you lower it, go no further than 0.01 (see the MAF benchmark below). |
| `--pascalx_varcutoff` | 0.99 | **Recommended:** 0.99. Between 0.95 and 1.0 it barely changes the results (ρ ≥ 0.997). |
| `--pascalx_gpu` | false (`custom_nextflow.config`: **true**) | Optional. It needs a CUDA node; the setup is described in [resources_and_troubleshooting.md](resources_and_troubleshooting.md#pascalx). |
| `--mbat_prop` | 0.9 | **Recommended:** 0.9 (the default of the mBAT authors). |
| `--mbat_ambiguous_maf` | 0.4 | **Recommended:** 0.4. Palindromic (A/T, C/G) SNPs with a GWAS or panel MAF above this are dropped from fastBAT / mBAT / mBAT-combo (see [palindromic SNPs](#palindromic-snps-in-fastbat-and-mbat)). 0.5 keeps all, 0 drops all palindromic SNPs. |
| `--mbat_max_failed_fraction` | 0.01 | **Recommended:** 0.01. MBAT_COMBO stops when more than this share of the scorable genes fails with an error (see [failed genes](#failed-genes-in-mbat_combo)). |
| `--vegas_memory_per_run_gb` | 16 | **Recommended:** 16. VEGAS2 tests the chromosomes in parallel inside one task, task memory / this value at a time (at most one per CPU). Lower it to run more chromosomes at once; raise it when many genes need the second pass (see [genes that do not fit in memory](#vegas2-genes-that-do-not-fit-in-memory)). |
| `--vegas_max_snps` | 0 (all) | Optional, for quick tests only: passes only the first N GWAS SNPs to VEGAS2. |

Further vegas2v2 options (e.g. `-top 10` for a top-10 % test, or `-max` for more simulations) can be set through `ext.args` of VEGAS2 in a `-c` config. `-chr` and `-genelist` are set by the pipeline and must not be passed.

`--mbat_fastbat_max_entries` (fastBAT chunk size for GCTA) was removed on 2026-11-14 together with GCTA. The fastBAT pruning cutoff is `mbat_combo.py --fastbat-r2` (default 0.9, as GCTA); it is not a pipeline parameter, but can be changed through `ext.args` of MBAT_COMBO in a `-c` config.

MAGMA truncation (`--magma_prune`) and PascalX truncation (`--pascalx_varcutoff`) are deliberately **not** kept in sync. Each method uses its own native default.

Moving both to "no truncation" changes the MAGMA–PascalX agreement only in the third decimal (r ≈ 0.82–0.85 either way). The remaining difference comes from the different statistics.

### PascalX MAF benchmark

The benchmark data:

- **Data:** AFib GWAS, positional ±10 kb (`merge_71cc35`), 1000G EUR with 503 people.
- **Run:** 2026-09.
- **Raw results:** `results_manual_test/maf_prune_bench/` (`runs.csv`, `report.html`).

| MAF | Genes vs 0.05 | Spearman vs 0.05 | Shared Bonferroni genes | Max Δ −log10 p |
|---|---|---|---|---|
| 0.10 | −554 | 0.93 | 90 % | 12.6 |
| **0.05** | – | 1 | 100 % | – |
| 0.01 | +262 | 0.91 | 88 % | 56.7 |
| 0.001 | +421 | 0.83 | 87 % | 56.7 |

- Lowering the MAF adds only 0.5–0.8 % more genes. At the same time it changes the scores of many genes that were already scored, in some cases strongly.
- With 503 panel samples, a SNP with MAF ≤ 0.001 appears only once or twice, so its LD cannot be estimated reliably. At MAF 0, SNPs that are monomorphic in the panel would also be included, and they have no LD at all.
- Memory (~160–170 GB) and run time barely change, so the reason to keep the MAF is result stability, not cost.

## Which genes each method scores

The methods do **not** score the same genes. All of them except VEGAS2 start from the same `.annot`, but each applies its own filters:

| A gene is missing when … | MAGMA | PascalX | mBAT | VEGAS2 |
|---|---|---|---|---|
| none of its SNPs is in GWAS ∩ panel | yes | yes | yes | yes |
| it is not in `gene_annotation.tsv` (chrX, MT, PAR; autosomes only) | – | yes | yes | yes (chr 1–22 of the GTF) |
| all of its SNPs have MAF < `pascalx_maf` | – | yes | – | – |
| all of its SNPs differ in allele frequency between GWAS and panel by > 0.2 | – | – | yes | – |
| all of its SNPs fail the allele check, are palindromic with MAF > `mbat_ambiguous_maf`, have missing genotypes or are monomorphic in the panel | – | – | yes | – |
| all of its mapped SNPs lie on another chromosome than the gene (trans, from TOM or Hi-C) | – | yes | – | – |
| its simulations do not fit in the task memory | – | – | – | yes ([details](#vegas2-genes-that-do-not-fit-in-memory)) |

fastBAT and mBAT (`--run_fastbat`, `--run_mbat`) score exactly the genes of mBAT-combo; the column "mBAT" stands for all three. VEGAS2 scores window-only rows only, so for eQTL, Hi-C or TOM rows it has no genes at all.

**Compared with GCTA's own `--mBAT-combo`**, the pipeline also scores genes with only 1 SNP and genes with more than 10,000 SNPs. GCTA 1.94.1 skips both in its window mode. Until 2026-11-14 the pipeline lost sets with more than 20,000 SNPs (GCTA 1.94.1 `--fastBAT` ignored them: 17 Hi-C+eQTL+TOM Cortex genes); since fastBAT is computed in `mbat_combo.py`, sets of any size are scored. The mBAT part is equivalent to GCTA ([validation.md](validation.md#mbat-against-gctas-native---mbat-combo)); P_fastBAT now uses an exact p value instead of GCTA's saddlepoint approximation ([validation.md](validation.md#fastbat-in-python-clean-room-replacement-of-gcta---fastbat)).

SNPs that are monomorphic in the panel are dropped by mBAT before the LD step. Only if no SNP is left does the gene drop out.

**`NSNPS` / `NPARAM` are not the same quantity in every method** (code review L4, documented 2026-11-16, values
unchanged): MAGMA writes its SNP count and the number of PCs it kept; PascalX the SNPs it used and `NPARAM = 0`
(no such value); mBAT-combo, fastBAT and mBAT write in both columns the usable SNPs **before** the fastBAT pruning
(No.SNPs; the pruned count and No.Eigenvalues are only in `mbat_combo_<id>.gene.assoc.mbat`); VEGAS2 writes its
nSNPs (the panel SNPs in the window) in both columns; GENE_META turns 0 into 1.
Compare methods on Z / p, not on these columns.

### PascalX scores cis SNPs only (code review C2, 2026-11-16)

Until 2026-11-16 PascalX `mapping` mode did **not** score the `.annot` sets as given:

1. it **added the SNPs of the gene body** (PascalX `load_mapping(..., joint=True)` is the default), even for eQTL-only or Hi-C-only mappings that do not contain them;
2. it **left out SNPs on other chromosomes** (trans): PascalX loads the LD of the gene's chromosome only.

**Fix (decision E1 (a)):** `pascalx_score.py` passes `joint=False`, so only the mapped SNPs are scored (for positional mappings with a 0 kb window the gene body is the mapping anyway). Trans SNPs are still left out, but counted: the log warns, and `pascalx/<id>.trans_snps.tsv` lists `GENE, NSNPS_MAPPED, NSNPS_TRANS` per gene (from the panel `.bim`). mBAT-combo does score trans SNPs, so for TOM / Hi-C mappings PascalX and mBAT still differ in those SNPs. Scoring trans SNPs in PascalX (LD across chromosomes) is possible later.

**Test (2026-11-16, scratchpad fixture):** the vendored `_calcGeneSNPcorr` returns `body, cis` for a mapping `cis, trans` with `joint=True` and `cis` with `joint=False`; a gene with 2 cis + 1 trans SNPs gets NSNPS 2 and one row in the trans table.

**Rerun needed:** PascalX for every row with eQTL, Hi-C or TOM (gene body no longer added). Positional rows with a window > 0 kb are unchanged (the window contains the body).

### Palindromic SNPs in fastBAT and mBAT

For A/T and C/G SNPs the alleles do not show which strand the GWAS used. MAGMA, PascalX and the baselines only use p values, so for them it does not matter. fastBAT does not depend on it either (sum of z², pruning on r²). mBAT's quadratic form uses the **sign of z**, and a GWAS on the other strand flips it. Near a frequency of 0.5 the 0.2 frequency check cannot detect that. In a two-SNP example with r = 0.5, flipping one sign changes P_mBAT from 2.5e-3 to 1.5e-8 (Codex review A-M2).

**Since 2026-11-16 (decision E6 (a)):** `mbat_combo.py --ambiguous-maf` (pipeline `--mbat_ambiguous_maf`, default 0.4) drops palindromic SNPs whose GWAS **or** panel MAF is above 0.4 (frequency 0.4–0.6), before the LD step; the log line "palindromic with MAF > 0.4" counts them. fastBAT drops them too, so that all three methods keep scoring the same SNPs (one usable set per gene, as GCTA's frequency filter). Common practice: LDSC `munge_sumstats` drops strand-ambiguous SNPs by default (all of them); the 0.4 band keeps the palindromic SNPs whose strand the frequency check can still resolve. `--mbat_ambiguous_maf 0` behaves like LDSC, 0.5 like before.

**Measured on the pipeline's `.ma` files (2026-11-16, 1000G EUR panel):** about 15 % of the SNPs are palindromic in every GWAS; MAF > 0.4 hits

| GWAS | SNPs in `.ma` | palindromic | dropped (GWAS or panel MAF > 0.4) |
|---|---|---|---|
| PGC1 (scz.swe.pgc1, no frequency column) | 9,426,589 | 1,442,257 (15.3 %) | 147,070 (1.56 %) |
| T2D (Mahajan 2018) | 14,886,344 | 2,223,579 (14.9 %) | 141,630 (0.95 %) |
| PGC2 (daner SCZ52) | 8,904,922 | 1,363,023 (15.3 %) | 163,966 (1.84 %) |

The panel has 3,570,634 palindromic SNPs, 164,378 of them with MAF > 0.4. **Rerun needed:** mBAT-combo, fastBAT and mBAT for every row.

### Failed genes in MBAT_COMBO

`mbat_combo.py` scores each gene in its own worker; an unexpected error in one gene (e.g. a failed eigendecomposition) must not stop a long task, but a systematic error must not hide either (Codex A-M3). **Since 2026-11-16 (decision E5 (b)):**

- every gene that is not scored is listed in `mbat_combo/`, `fastbat/` or `mbat/` as `<id>.gene_status.tsv` (`Gene, Status, No.SNPs, Reason`): `skipped` (no SNP in GWAS ∩ panel, not in `gene_annotation.tsv`, no usable SNP) or `failed` (the error message);
- the task stops (exit 1) when more than `--mbat_max_failed_fraction` (0.01) of the scorable genes fail;
- a p value that cannot be computed (non-finite inversion result, A-M1) is an error of that gene, not p = 0 or 1. Statistics outside double range get their exact limit instead (P(Q > x) = 1 when even P(χ²₁ < x) < 1e-17, 0 when P(χ²ₙ > x) underflows); before, x = 1e-155 gave p = 0 instead of 1. The validated accuracy (Codex numerical harness, 2026-11-16 rerun) is unchanged.

**Why the filters differ.** Each filter protects the weak point of its own model:

- **MAGMA** prunes redundant SNPs itself through its PC regression. Rare SNPs do little damage there, so MAGMA has no MAF filter.
- **PascalX** computes the null distribution directly from the LD eigenvalues, so noisy LD of rare SNPs distorts its p-value.
- **mBAT** (as GCTA) uses the frequency check to catch allele, strand or population mismatches.
- PascalX and mBAT take gene positions from the annotation, which has autosomes only.

**What happens to the missing genes.** They are not filled in with p = 1:

- They are absent from that method's `genes.out`.
- The report shows them as "not scored in this run".
- GENE_META runs per method, and MAGMA `--meta` combines a gene from the parts it appears in.

Gene counts in the SCZ/T2D run of 2026-11-12:

- **PascalX**: 3,190 fewer genes than MAGMA for PGC2 positional (median 1 SNP) and 6,869 fewer for T2D. With 50 kb windows there is almost no difference.
- **mBAT**: 5–25 fewer genes for positional mappings and up to about 200 fewer for TOM mappings. For PGC2_eQTL_TOM_Hippocampus, 174 of the 195 missing genes are not in the annotation. They have many SNPs (median 116) because TOM gave them the SNPs of their co-expression partner.

**Recommendation:** compare methods only on the **gene intersection**. That applies to correlations and to hit counts against reference lists such as SZDB. Otherwise MAGMA gains an advantage just because it scores more genes.

### VEGAS2: genes that do not fit in memory

vegas2v2 draws all simulations of a gene as one matrix (simulations × SNPs). A gene with ~2,000 SNPs that needs 10⁶ simulations takes ~50 GB. When such a run is killed, vegas2v2 only loses that gene and still exits 0, so the VEGAS2 task checks the output itself:

1. **Pass 1:** the chromosomes run in parallel, as many as the task memory allows (`--vegas_memory_per_run_gb` each, at most one per CPU), largest chromosome first.
2. **Pass 2:** genes whose run was killed are run again one at a time, each with the whole task memory, and added to their chromosome's output.
3. **Still too large:** genes killed in pass 2 as well are listed in `vegas2/<id>.vegas2.failed_genes.tsv` (`CHR`, `GENE`, `START`, `STOP`, `NSNPS_WINDOW`) with a warning, and the task succeeds without them. A retry on the same memory would fail the same way. More memory for VEGAS2 (its label or `resourceLimits`) lets more of them through.

## How well the methods agree

In the SCZ + T2D run of 2026-11-12 (77 analyses), the Spearman ρ of −log10 p on the gene intersection was:

| Pair | Median | Range |
|---|---|---|
| MAGMA ↔ PascalX | 0.91 | 0.82–0.95 |
| MAGMA ↔ mBAT | 0.91 | 0.78–0.92 |
| PascalX ↔ mBAT | 0.79 | 0.65–0.83 |

- Agreement is lowest for T2D and for the 10/50 kb windows, and there all three methods are lower together.
- λ_GC (MAGMA: 1.6–4.0) rises with sample size: PGC1_Sweden < PGC2 < PGC_meta.
- More on validation is in [validation.md](validation.md).

How PascalX and mBAT-combo work step by step is described in [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md).
