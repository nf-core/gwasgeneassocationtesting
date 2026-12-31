# PascalX and mBAT-combo: how they work in this pipeline

Both methods are gene-scoring methods: they take SNP-level GWAS p-values and aggregate them to a gene-level p-value. They sit alongside MAGMA and the SNP-p-value baselines in the pipeline and produce the same output column format (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`) so everything downstream is interchangeable.

Both score the pipeline's merged `.annot`, the same positional + eQTL + Hi-C + TOM SNP sets that MAGMA uses.
- **mBAT-combo** always does this (own Python implementation of fastBAT, mBAT and ACAT; GCTA is not used).
- **PascalX** does this in its default mode, `--pascalx_mode mapping`. With `native` it uses its own window instead (the row's `pos_window_up`), and then only rows with positional windows alone are scored.

The requirements, the parameters, the recommendations and which genes each method scores are described in [scoring_methods.md](scoring_methods.md). This page covers how the two methods work internally.

---

## Shared upstream context

### What the pipeline has already done before these two processes run

1. **MAGMA_PASCALX_BASELINE_GWAS_CONVERTER** converts each raw GWAS file into two columns, `SNP` (the reference panel's id) + `P`, once per GWAS. Effect sizes (beta, SE, freq) are dropped. MAGMA, PascalX, the baselines and the report read this file; mBAT-combo has its own converter (below).

2. **Mapping modules** (SNP2GENE_POSITIONAL, SNP2GENE_EQTL, SNP2GENE_HIC, SNP2GENE_TOM) build per-strategy pickle files and **SNP2GENE_MERGE** unifies them into a single `.annot` file per unique mapping combination. Each line in the `.annot` is:
   ```
   ENSG00000XXXXX<TAB>chr:start:end<TAB>CHR:POS:REF:ALT<TAB>CHR:POS:REF:ALT ...
   ```
   This file is what the `mapping mode` of both PascalX and mBAT-combo consume.

3. **PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER** converts the GENCODE GTF into a flat TSV:
   ```
   gene_id  chr  start  end  strand  symbol
   ```
   This is used to fill position columns in outputs when the scoring tool does not provide them itself.

Neither PascalX nor mBAT-combo are chained off MAGMA — they branch off the raw GWAS input directly, which is why they can run in parallel with MAGMA.

---

## PascalX

### What it does

PascalX computes gene p-values by treating the set of SNP p-values inside a gene's window (or explicit SNP set) as a chi-squared mixture and using LD from a reference panel to account for correlations. The statistical model is a weighted sum of chi-squared variables; the weights come from the eigendecomposition of the LD matrix.

### Reference panel build (PASCALX_REFPANEL_CONVERTER)

PascalX needs its own binary reference panel format — it cannot read PLINK `.bed` files directly.

**Input:** the same EUR 1000 Genomes PLINK bfiles used by MAGMA (`bfile_prefix`).

**What happens:**
1. PLINK recodes each autosome (chr 1–22) into transposed 1/2-coded genotypes: `EUR.chrN.tped`, then gzipped to `EUR.chrN.tped.gz`.
2. `pascalx_refpanel_converter.py` calls `PascalX.refpanel.set_refpanel()` which reads each `.tped.gz` and writes `EUR.chrN.db` + `EUR.chrN.idx.gz` — PascalX's native binary format.

**Output:** a `pascalx_refpanel/` directory with 22 chromosome `.db`/`.idx.gz` pairs. This is cached as a pipeline output (`params.pascalx_refpanel_dir`) so the expensive conversion only happens once.

### Scoring (PASCALX process)

**Inputs per task:**
| Input | Description |
|---|---|
| `meta` | Task metadata: `id`, `trait_id`, `num_samples` |
| `gwas_file` | Normalized GWAS (SNP + P columns, CHR:POS:REF:ALT IDs) |
| `mapping_annot` | Pipeline `.annot` file — used in `mapping` mode (default) |
| `refpanel/` | Pre-built PascalX binary panel directory |
| `annotation` | Gene annotation TSV (gene_id chr start end strand symbol) |

**What `pascalx_score.py` does step by step:**

1. **Load reference panel** — `genescorer.chi2sum(...)` initialises the scoring engine; `load_refpanel()` memory-maps the `.db` files for all 22 chromosomes.

2. **Load gene positions** — `load_genome()` reads the annotation TSV and tells PascalX where each gene starts/ends. The Ensembl gene id is used as both the gene identifier and the symbol so output keys match MAGMA.

3. **Load GWAS p-values** — `load_GWAS()` reads the two-column file of MAGMA_PASCALX_BASELINE_GWAS_CONVERTER. Column 0 is the SNP id (CHR:POS:REF:ALT), column 1 is P.

4. **SNP-to-gene mapping (two modes):**
   - **`mapping` (default):** `annot_to_mapping()` converts the `.annot` file (one gene per line, SNPs in tab-separated columns) into a flat two-column `gene_id <TAB> snp_id` file. `load_mapping()` then overrides PascalX's positional assignment with these explicit pairs, so distal eQTL and Hi-C links are honoured.
   - **`native`:** PascalX assigns SNPs itself, using a window of the row's `pos_window_up` bp around each gene body (`--window`). No `.annot` is needed; only window-only rows are scored.

5. **Score all genes** — `score_all()` computes the chi-squared mixture p-value for every gene that has at least one matching SNP in the reference panel, respecting the MAF cutoff (`params.pascalx_maf`, default 0.05) and LD approximation variance cutoff (`params.pascalx_varcutoff`, default 0.99).

6. **Write output** — `save_scores()` writes a raw `gene P` file; the script joins the SNP count returned by `score_all()` and gene positions from the annotation TSV, converts P to ZSTAT via the inverse normal CDF, and writes the shared `*.genes.out` format. NSNPS is the number of SNPs used by PascalX; NPARAM is set to 0 because no equivalent value is provided.

**Ids:** one task per trait × mapping, id `pascalx_<hash>`. The hash is the same as for the MAGMA task of that row, with the prefix swapped.

---

## mBAT-combo

### What it does

mBAT-combo computes two gene tests from the same LD matrix and combines them:

- **P_fastBAT** (Bakshi et al., Sci Rep 2016): the statistic is the sum of the SNP χ² values, (b/se)², over the set after LD pruning (of every pair with r² > 0.9 one SNP is dropped). Under the null it is distributed as Σⱼ λⱼ χ²₁, where λⱼ are the eigenvalues of the pruned LD matrix.
- **P_mBAT** (Li et al., Am J Hum Genet 2023): the z scores (beta/SE) projected onto the top eigenvectors of the LD matrix (90 % of the eigenvalue sum), a χ² test with k degrees of freedom.
- **P_mBATcombo**: the ACAT (Cauchy) combination of P_fastBAT and P_mBAT. This is the reported mBAT-combo p value.

It needs **effect sizes** (beta, SE, allele frequencies), not only p values, because P_mBAT uses the signed z scores. This is why it reads the *raw* GWAS file rather than the SNP P file.

Since 2026-11-14 all three come from `bin/mbat_combo.py` (Python, numpy/scipy/pandas), our own code. GCTA and PLINK are no longer used by the pipeline. Validation: [validation.md](validation.md#fastbat-in-python-clean-room-replacement-of-gcta---fastbat).

### Module structure (nf-core module specification)

| Process | Command | Runs | Label | Output |
|---|---|---|---|---|
| MBAT_COMBO_GWAS_CONVERTER (`modules/local/mbat_combo_gwas_converter`) | `mbat_combo_gwas_converter.py` | once per GWAS file × sample size (id `ma_<hash>`) | `process_low` | `<id>.ma` → `mbat_combo_gwas_converter/` |
| MBAT_COMBO (`modules/local/mbat_combo`) | `mbat_combo.py` | once per GWAS × mapping (id `mbat_combo_<hash>`) | `process_medium` + `process_long`; 8 CPUs and 32 GB × attempt in `conf/modules.config` | `<id>.gene.assoc.mbat`, `<id>.gene_status.tsv` → `mbat_combo/`, `fastbat/`, `mbat/` (one copy per reported tool, renamed `<tool>_<hash>.*`) |
| MBAT_COMBO_OUTPUT_CONVERTER (`modules/local/mbat_combo_output_converter`) | `mbat_combo_output_converter.py` | once per MBAT_COMBO task and reported tool (`mbat_combo_`, `fastbat_`, `mbat_`) | `process_single` | `<id>.genes.out` → `mbat_combo_output_converter/` |

Why it is split this way (decided 2026-11-14, from section 2.1 of [nf_core_specifications.md](../nf_core_specifications.md)):

- **One module = one command.** The old MBAT_COMBO ran eight tools in one script block (mbat_combo_gwas_converter, GCTA `--freq`, fill-freq, set-list chunking, PLINK, GCTA fastBAT via `xargs`, the mBAT script, the converter). Now every module runs exactly one script.
- **fastBAT and mBAT stay in one process.** Both need the same genotypes and LD of the set; splitting them would read the `.bed` and build the LD twice. The unit "one LD per set → three p values" is the right granularity.
- **Formatting is its own small process.** MBAT_COMBO_OUTPUT_CONVERTER writes the `.genes.out` of all three tools, including mBAT-combo (`--p-column P_mBATcombo`), so MBAT_COMBO only computes. This replaces MBAT_COMPONENT_SCORES (which only did fastBAT and mBAT).
- **No PLINK step.** `mbat_combo.py` reads only the set SNPs from the full panel (`pread` on their rows). On the two largest tasks this costs about as much as the old PLINK cut and gives byte-identical results (see "Run time and memory" below), so a separate `plink --extract` process would add a task and a 0.6–0.9 GB intermediate file for nothing.
- **The `.ma` is built once per GWAS.** Before, every mapping of a GWAS rebuilt the same `.ma` (5 times for the 5 PGC2 mappings).
- **Options via `ext.args`.** The modules read no `params`. `conf/modules.config` sets `ext.args` closures: MBAT_COMBO_GWAS_CONVERTER gets `--num-samples ${meta.num_samples}`, `--sep` and the column fallbacks (`chr_col`, `pos_col`, `norm_pval_col`, `ma_*_col`, only when set); MBAT_COMBO gets `--prop ${params.mbat_prop} --eigen-tie-tol 1e-9 --ambiguous-maf ${params.mbat_ambiguous_maf} --max-failed-fraction ${params.mbat_max_failed_fraction}`; MBAT_COMBO_OUTPUT_CONVERTER gets `--p-column ${meta.p_column} --num-samples ${meta.num_samples}`. A `-c` config can override any of them.
- **One bundled resource label** per module (+ the `process_long` modifier for MBAT_COMBO), a `stub:` block, a `meta.yml`, outputs with named extensions (`*.ma`, `*.gene.assoc.mbat`, `*.genes.out`), and a `versions.yml` with every tool (python, numpy, scipy, pandas). The pipeline collects `versions.yml` files into `ch_versions`, not the `versions` topic, so the modules follow that.
- **Licence:** `mbat_combo_gwas_converter.py`, `mbat_combo.py`, `mbat_combo_output_converter.py` and `snp_matching.py` carry the MIT header (`SPDX-License-Identifier: MIT`, as in `LICENSE`). No GCTA (GPLv3) code is bundled or translated; see "How fastBAT was reimplemented" below.
- **Where the local modules still deviate from the specification:** they have only a conda environment (no pinned container yet, see [roadmap.md](../roadmap.md)); they use the custom meta keys `num_samples` and `p_column` (allowed for local modules; the values go through `ext.args` as the specification asks); the Python code is in `bin/` rather than module templates; and there are no module-level nf-tests.

### Step 1 — Build the COJO `.ma` file (MBAT_COMBO_GWAS_CONVERTER, `mbat_combo_gwas_converter.py`)

The SNP P file of MAGMA/PascalX has only SNP id and p-value; it does not carry beta, SE, or allele frequencies. `mbat_combo_gwas_converter.py` reads the **raw** GWAS file and emits the eight-column GCTA COJO format:

```
SNP  A1  A2  freq  b  se  p  N
```

- Columns are found **by header name**, with the same aliases as the other GWAS converters (shared in `bin/snp_matching.py`), so GWAS files with different layouts can be scored in one run. The `chr_col`, `pos_col`, `norm_pval_col` and `ma_*_col` params are only 1-based fallbacks for headers that are not recognised, and they apply to every GWAS of the run.
- `SNP` is the reference panel's id, assigned by `match_to_reference` against the `.bim` exactly as in the other GWAS converters (allele order does not matter; non-palindromic strand complements are matched too). Strand-flipped variants get complemented alleles, so `mbat_combo.py` can align them to the panel. **Palindromic (A/T, C/G) SNPs are matched by their allele pair as given**, so their strand stays unknown; that is harmless for the p-value methods but not for the sign of z, so `mbat_combo.py` drops the ambiguous ones (Step 2, point 3).
- `A1` = effect allele: the allele named by a tagged effect header (`Effect_A2`, `beta_a1`, `OR_A2`, ...), else the `effect_allele` / `ea` / `a1` column. `A2` = the other allele. A tagged frequency header (`Freq_A2`, `FREQ_A1`, `FRQ_U_<n>`) does not choose the effect allele; it only says which allele the frequency belongs to.
- `b` = beta; an odds-ratio column (`OR`) is converted to b = ln(OR). `se` = standard error, `p` = p-value.
- `freq` = A1 frequency. Ricopili/PGC `FRQ_U_<n>` (controls) is preferred over `FRQ_A_<n>` (cases). A tagged frequency is oriented **per row** (since 2026-11-16, code review A-H3): kept if its allele column equals the effect allele, 1 - freq if it equals the other allele, NA otherwise. A variant without a frequency (no column, or NA) keeps `NA`; `mbat_combo.py` takes the panel frequency for it (Step 2). Until 2026-11-14 this was a separate `gcta64 --freq` + `mbat_combo_gwas_converter.py fill-freq` step; the result is the same (tested, see validation.md).
- `N` = `meta.num_samples` from the samplesheet (via `ext.args`).
- Rows with a missing value (chromosome, position, allele, effect, SE, p) are skipped and counted, and so are variants not in the panel. Rows with an impossible value (non-numeric, p outside [0, 1], SE not finite or ≤ 0, beta not finite, OR ≤ 0, frequency outside [0, 1], position not a positive whole number) are dropped and counted per reason; more than `--gwas_max_invalid_fraction` (0.01) of them stops the step (since 2026-11-16, decision E4 (a); shared `RowFilter` in `snp_matching.py`, also used by the other GWAS converters). The step fails if no variant matches the panel.

The file is read in chunks of 2M rows, so it scales to multi-GB inputs. PGC2 SCZ (10.2M variants → 8.9M in the panel, 25M-variant `.bim`): 12 min 23 s and 10.8 GB (sacct MaxRSS, 2026-11-14), once per GWAS instead of once per mapping; the output is byte-identical to the `.ma` of the 2026-11-12 task.

### Step 2 — fastBAT, mBAT and ACAT (MBAT_COMBO, `mbat_combo.py`)

`bin/mbat_combo.py` computes all three p values. Since 2026-11-13 it replaces `mbat_combo_fork.R` (mBAT part, see the history below), and since 2026-11-14 also GCTA `--fastBAT`. CLI: `--ma --annot --bfile --annotation --prop --eigen-tie-tol --fastbat-r2 --threads --out` (and `--bed-allele`, default A1).

**Once, before scoring (parent process):**

1. **Panel, GWAS and sets.** `.bim` (full panel, 25M variants), `.fam` and `.ma` are read with the pandas C parser. The `.ma` columns are taken by position (SNP A1 A2 freq b se p N); the first row of a duplicated id wins in both files. Only panel SNPs that are in the GWAS are kept, and the `.annot` sets (a gene listed twice keeps its last line) are mapped to them with one hash index. Each set keeps its `.annot` order (needed for the fastBAT pruning order); a SNP repeated within a set counts once. Only genes in `gene_annotation.tsv` (the same gene set PascalX scores) are scored; the number of skipped genes is logged.
2. **`.bed` statistics** for the SNPs of the sets only (own reader: SNP-major, 2-bit codes 00 = hom A1, 01 = missing, 10 = het, 11 = hom A2, read with `pread` in runs of nearby rows, counted with popcounts): A1 frequency (A1 = `.bim` column 5), missing genotypes, monomorphic (fewer than two distinct genotypes). No PLINK cut is needed: only the set SNPs' rows are decoded. Rows less than 65 rows apart are fetched in one `pread`, so short gaps between set SNPs are read along with them (an I/O optimisation; the `.bim` and `.ma` are read in full anyway).
3. **Allele alignment.** GWAS A1/A2 equal to `.bim` A1/A2 are kept; swapped ones get −beta and 1 − freq; any other combination (including strand complements) is dropped. **A missing GWAS frequency is replaced by the panel frequency** (so it always passes the next check). SNPs whose aligned frequency differs from the panel A1 frequency by more than 0.2 are dropped (as GCTA `--diff-freq 0.2`). SNPs with missing genotypes or monomorphic in the panel are dropped. **Palindromic SNPs (A/T, C/G) whose GWAS or panel MAF is above `--ambiguous-maf`** (`params.mbat_ambiguous_maf`, default 0.4) are dropped too, because their strand and so the sign of z cannot be resolved (since 2026-11-16, decision E6 (a); 0.95–1.84 % of the GWAS SNPs, [scoring_methods.md](scoring_methods.md#palindromic-snps-in-fastbat-and-mbat)). Non-finite z (beta or SE) is dropped. These filters are per SNP, so they are applied once for all sets; fastBAT and mBAT use the same SNPs.
4. **Sets** are stored as CSR arrays (offsets + local SNP indices in set order). A set left without usable SNPs is not scored; the genes are logged ("Skipping N genes without a usable SNP …"; 10–28 per PGC2 task, the same genes as GCTA's former `*.fastbat_failed_sets.txt`).

Start-up (all of this) takes 75–107 s on the full panel for the five PGC2 tasks (reading the 25M-variant `.bim` and the 8.9M-row `.ma`: ~50 s).

**Per gene, in `--threads` forked workers** (`multiprocessing` with fork, largest sets first, one gene per task; BLAS pinned to one thread; the workers only read numpy arrays, so copy-on-write keeps them shared; the `.bed` is read with `pread` instead of `mmap`, so a worker's RSS holds only its own genotypes):

5. **Genotypes** of the set's SNPs (in panel order), standardised to X (rows = SNPs, centred, unit norm), so R = XXᵀ is the Pearson correlation.
6. **Eigen-decomposition** of R. n ≤ N (503 EUR samples): `scipy.linalg.eigh` of R (LAPACK `syevr`). n > N: R has rank ≤ N, so the thin SVD of X (n × N) gives its non-zero eigenpairs (values s², vectors U) at O(n·N²) without the n × n matrix. LAPACK `gesdd` sometimes does not converge; then `gesvd`, then the N × N Gram matrix XᵀX (`eigh`, U = XW/√λ). Each fallback is logged. In the 5 validation tasks `gesdd` failed for one set in 3 (10 kb in an earlier run) of them, and `gesvd` succeeded every time.
7. **P_mBAT.** Keep eigenvalues λ > 1e-10, sorted decreasingly; k = the smallest index whose cumulative λ sum exceeds `--prop` (`params.mbat_prop`, default 0.9) of the total (prop = 1: all positive λ). **Ties (since 2026-11-14):** k is extended over the eigenvalues tied with λ_k (λ_k − λ_k+1 ≤ `--eigen-tie-tol` × λ_1, default 1e-9). With 0 the cut is not exactly plain: exactly equal eigenvalues are still kept together (e.g. λ = 3, 1, 1, 1, 0.2 with prop 0.6 keeps k = 4, a plain cut 3). Within a group of equal eigenvalues the eigenvectors are only defined up to a rotation, so a cut inside the group made χ² depend on the eigensolver (GCTA, R and numpy all disagreed for T2D; [validation.md](validation.md#first-pipeline-run-of-the-python-chain-2026-11-14)). Such groups come from panel singletons: each adds an eigenvalue 1 + 1/(N−1). χ² = Σ_{i≤k} (u_iᵀz)²/λ_i, P_mBAT = upper χ² tail with k df; No.Eigenvalues = k.
8. **fastBAT.**
   - *Pruning* (`--fastbat-r2`, default 0.9 as GCTA): every pair of the set's SNPs with r² > 0.9 is an edge. The SNPs are ranked by their number of edges within the set (fewest first, ties in set order), and of every edge the later-ranked SNP is dropped. The correlations are computed in blocks of 256 rows, so a 28,000-SNP set needs no 28,000² matrix. Two passes over the blocks (first the edge counts, then the drops) keep no edge list, so memory grows linearly with the set size even when every pair is in LD (since 2026-11-16, Codex A-M4: the edge list of a dense 28,000-SNP set took ~3–9 GB per worker; see validation.md, step 3).
   - *Statistic:* Chisq_fastBAT = Σ (b/se)² over the kept SNPs.
   - *Null:* the eigenvalues of the kept SNPs' LD (k ≤ N: `eigvalsh` of the k × k matrix, else of the N × N Gram matrix; if nothing was pruned, the eigenvalues of step 6 are reused), λ > 1e-10.
   - *P_fastBAT* = P(Σ λⱼ χ²₁ > Chisq) by `wchisq_sf()`: exact numerical inversion of the moment generating function (the Bromwich integral of M(s)e^{−sx}/s) along a parabola s = c + ατ² + iτ through the saddle point c of the cumulant generating function, which opens to the right around the branch cuts at 1/(2λⱼ). On this path the integrand decays like a Gaussian, the trapezoid rule converges geometrically, and the factor exp(K(c) − cx) is taken out, so the relative error on the test bank (48 spectra with 1–3,000 eigenvalues, p 0.9 … 1e-300; 50-digit mpmath references and closed forms, see validation.md) is ≤ 3e-13 (2.5e-12 for 3,000 eigenvalues). That bound is measured on these spectra, not proven for every spectrum; a non-finite result is a gene error (point 10). Below the double range (≈ 1e-308) a p value underflows to 0, e.g. the single-eigenvalue / mBAT `chi2.sf` at χ² = 1450, df = 1 gives 0 instead of 2.9e-317; `mbat_combo_output_converter.py` writes such p as 1e-300. The saddle point is found by Newton steps in log(1 − 2c) with bisection safeguard; near the mean (pole of 1/s close to the saddle point) the path crosses the real axis further out, and below the mean the formula P = 1 + I(c < 0) is used. A single eigenvalue gives the exact χ²₁ tail. Typical cost: 0.8 ms per p value (median over the test bank; at most 27 ms for 3,000 eigenvalues).
   - No size limit: sets of any size are scored (GCTA 1.94.1 ignored sets with more than 20,000 SNPs).
9. **TopSNP** = the retained SNP with the smallest GWAS p (the `.ma` p column); on an exact tie the first in panel order (chromosome, position). SNP_start / SNP_end = the set's SNPs with the smallest / largest base-pair position regardless of chromosome (the R driver's definition, kept).
10. A failing gene is logged ("Gene …: …") and skips only that gene. Since 2026-11-16 (decision E5 (b)) every gene that is not scored is listed with its reason in `<id>.gene_status.tsv` (`skipped` / `failed`), a non-finite p value counts as a failure, and the task stops when more than `--max-failed-fraction` (`params.mbat_max_failed_fraction`, 0.01) of the scorable genes fail ([scoring_methods.md](scoring_methods.md#failed-genes-in-mbat_combo)).

**In the parent, per gene:**

11. **P_mBATcombo** = ACAT(P_fastBAT, P_mBAT) with equal weights: T = mean(tan((0.5 − p_i)π)), P = upper tail of the standard Cauchy at T. It is computed without cancellation: tan((0.5 − p)π) as cot(πp) (as 1/(πp) below 1e-15), the tail as atan(1/T)/π for T > 0, and scaled for p < 1e-300. p = 0 gives 0, p = 1 is taken as 1 − 1e-16 (as GCTA), NaN is ignored. Matches a 400-digit mpmath reference to < 4e-16. P_fastBAT now enters with full double precision (GCTA printed 6 digits).
12. **Chr / Start / End** from the gene annotation (an eQTL/Hi-C/TOM set can hold SNPs on other chromosomes).

The result table (tab-separated, numbers with 15 significant digits) has one row per gene in `.annot` order with columns: `Gene Chr Start End No.SNPs SNP_start SNP_end TopSNP TopSNP_Pvalue No.Eigenvalues Chisq_mBAT P_mBATcombo P_mBAT Chisq_fastBAT P_fastBAT` (unchanged). No.SNPs is the number of usable SNPs before the fastBAT pruning (the mBAT set).

**Run time and memory** (genome-wide, 8 CPUs, exbio-cpu, 2026-11-14; MBAT_COMBO with the full 1000G EUR panel; sacct MaxRSS, which counts every forked worker):

| Task | MBAT_COMBO new: wall / MaxRSS | of it start-up | old MBAT_COMBO task 2026-11-12 (.ma + GCTA fastBAT + R driver): wall / peak RSS |
|---|---|---|---|
| Positional 0 kb | 3 min 04 s / 4.7 GB | 77 s | 25 min / 23 GB |
| Positional 10 kb | 3 min 38 s / 5.9 GB | 85 s | 39 min / 32 GB |
| Positional 50 kb | 6 min 51 s / 12.7 GB | 107 s | 56 min / 47 GB |
| eQTL+TOM Hippocampus | 3 min 24 s / 5.0 GB | 75 s | 30 min / 28 GB |
| Hi-C+eQTL+TOM Cortex | 7 min 12 s / 7.1 GB | 88 s | 37 min / 32 GB |

- Plus MBAT_COMBO_GWAS_CONVERTER once per GWAS (12 min 23 s, 10.8 GB) and MBAT_COMBO_OUTPUT_CONVERTER per reported tool (~2 s, 0.2 GB). For the five PGC2 mappings the whole chain takes 36 min of task time instead of 188 min; per MBAT_COMBO task it is 5–11× faster with 3.7–5.6× less memory (old: Nextflow trace peak_rss).
- **Full panel against a PLINK cut** (50 kb / Cortex, same node type): `plink --extract --keep-allele-order --make-bed` takes 37 / 47 s and 17.8 GB, `mbat_combo.py` on the cut panel then 5 min 38 s / 5 min 39 s; on the full panel it takes 6 min 45 s / 7 min 07 s. The outputs are byte-identical. The PLINK step would save 0.5–0.7 min but needs 1.4–2.5× the memory of the whole MBAT_COMBO task, an extra task and a 0.6–1.0 GB intermediate panel, so it was dropped.
- `/usr/bin/time` (largest single process): 4.8–7.4 GB. The times vary by about ±20 % with the node load.
- The configured resources (8 CPUs, 32 GB × attempt, `process_long`) leave room for larger GWAS or mappings.

**Set sizes** (why the SVD path matters): large sets are not specific to the extensions; long genes already have them in positional mapping. Set sizes after the GWAS/panel filter (No.SNPs of the mBAT output), PGC2, run 2026-11-12, counted 2026-11-13:

   | Mapping | genes | median SNPs | max | > 503 (SVD path) | > 1,000 | > 10,000 | Σ(n/1000)³ (relative `eigen()` cost) |
   |---|---|---|---|---|---|---|---|
   | Positional 0 kb | 44,331 | 18 | 18,372 | 2,269 (5 %) | 891 | 3 | 24,500 |
   | Positional 10 kb | 54,035 | 85 | 18,535 | 2,785 (5 %) | 976 | 3 | 26,100 |
   | Positional 50 kb | 54,395 | 358 | 19,023 | 11,462 (21 %) | 1,799 | 3 | 38,400 |
   | eQTL+TOM Hippocampus | 45,037 | 24 | 18,372 | 3,805 (8 %) | 1,282 | 13 | 67,600 |
   | Hi-C+eQTL+TOM Cortex | 44,563 | 34 | 19,850 | 4,844 (11 %) | 2,303 | 78 | 302,500 |

   - The cubic `eigen()` cost is dominated by the few largest sets: the 3 positional genes above 10,000 SNPs alone account for a large part of it.
   - Hi-C+eQTL+TOM costs about 12× as much as positional 0 kb, and eQTL+TOM about 3×.
   - Since 2026-11-14 Cortex also has the 17 sets with 20,401–28,611 SNPs that GCTA 1.94.1 fastBAT ignored (44,582 genes).
   - Before the GWAS filter the `.annot` sets are 2–3× larger. Positional 0 kb has up to 43,537 panel SNPs per gene, which would mean a 15 GB `R` plus 15 GB of eigenvectors.

### Step 3 — Convert to the shared output format (MBAT_COMBO_OUTPUT_CONVERTER, `mbat_combo_output_converter.py`)

The `.gene.assoc.mbat` uses different column names than MAGMA. `mbat_combo_output_converter.py`, once per reported tool:

- takes the column given by `--p-column` (`P_mBATcombo` for `mbat_combo_<hash>`, `P_fastBAT` for `fastbat_<hash>`, `P_mBAT` for `mbat_<hash>`; set from `meta.p_column` through `ext.args`);
- takes CHR/START/STOP from the gene annotation when the table lacks them, and drops genes without a position;
- derives ZSTAT from P via the inverse normal CDF;
- writes the shared `GENE CHR START STOP NSNPS NPARAM N ZSTAT P` format.

### Ids

One MBAT_COMBO task per trait × mapping, id `mbat_combo_<hash>`. The hash is the same as for the MAGMA task of that row, with the prefix swapped. The id stays `mbat_combo_<hash>` whichever of the three tools are reported, so `-resume` reuses it. MBAT_COMBO_GWAS_CONVERTER has its own id `ma_<md5(gwas key, sample size)>`.

### How fastBAT was reimplemented (licence, black-box tests)

GCTA's source is GPLv3 and the pipeline is MIT, so the fastBAT code of GCTA was **not** read or translated (nor GPL packages such as CompQuadForm). The method comes from the fastBAT paper (Bakshi et al. 2016); the details the paper leaves open were found by running the GCTA binaries (1.94.1 and 1.95.4, MIT-licensed) on small synthetic panels (`results_manual_test/mbat_validation/fastbat_python/blackbox/`, 2026-11-14):

- **Statistic:** Chisq(Obs) = Σ (b/se)² over the kept SNPs (the `.ma` p column is not used; a SNP with b/se = 2 and p = 0.5 counts 4).
- **No.SNPs** in GCTA's `.fastbat` = the number of SNPs **after** pruning. (The pipeline's No.SNPs column is the mBAT count before pruning, unchanged.)
- **Cutoff:** "maximum LD cutoff 0.948683" = √0.9, i.e. r² > 0.9 (`--fastBAT-ld-cutoff 0.9`). The scoring-methods table used to say |r| > 0.9; that was wrong.
- **Which SNP is dropped:** independent of the set order for paths and stars (a hub correlated with three leaves is dropped, the leaves kept; a 4-SNP chain keeps its two ends), and the first-listed SNP kept for a pair. All 116 test sets without monomorphic or missing-genotype SNPs fit "rank by number of high-LD partners within the set, fewest first, ties in set order; drop the later of each pair"; greedy rules in set order or in position order do not fit.
- **Context:** the result for a set does not depend on the other sets of the run (the whole 300-set chunk of ENSG00000101082 gives the same as the set alone).
- **Single-SNP sets:** exact χ²₁ tail. **Sets with 2+ SNPs:** GCTA's p value equals the Barndorff-Nielsen saddlepoint approximation (r* formula, Kuonen 1999) on the pruned eigenvalues to ~1e-6 (242 real Cortex genes: median relative difference 2.8e-6), not an exact method. For a single eigenvalue (a set pruned to one SNP) its error is +3 % at p = 0.05, +13 % at 1e-15 and +33 % at 1e-257. This is why the new P_fastBAT differs systematically from GCTA's (validation.md).
- **Monomorphic SNPs** are kept by GCTA fastBAT: their χ² is added to Chisq(Obs) but they get eigenvalue 0. The pipeline drops them (as for mBAT; the 1000G EUR panel has 1 such SNP among the PGC2 SNPs). SNPs with missing genotypes are kept by GCTA (mean-imputed LD); the pipeline drops them (the EUR panel has none).
- GCTA computes Chisq(Obs) wrongly for |b/se| ≳ 30 (z = 30 gave 1176 instead of 900, z ≥ 38 gave −9); the pipeline uses (b/se)² as is.

### How GCTA computes mBAT-combo, compared with this pipeline

Source: `main/mbat.cpp` of [jianyangqt/gcta](https://github.com/jianyangqt/gcta), read on 2026-11-13 for the mBAT part only (not fastBAT, see above). The method itself is described in the mBAT-combo paper (Li et al., Am J Hum Genet 2023).

| Step | GCTA `--mBAT-combo` | Pipeline |
|---|---|---|
| LD | `C = XᵀX`, normalised to a correlation, of the centred panel genotypes, in **float32** | Pearson correlation of the panel genotypes, in float64 |
| Eigen-decomposition | full `n × n` `SelfAdjointEigenSolver` (Eigen library), O(n³), for every set size | `eigh` for n ≤ 503; for n > 503 the SVD of the n × 503 genotypes (O(n·503²)), with fallbacks `gesvd` and the Gram matrix |
| Truncation | eigenvalues > 1e-10, keep the top ones until `--mBAT-svd-gamma` (0.9) of their sum | identical, except that eigenvalues tied with the last one kept are kept too (2026-11-14, deliberate) |
| Statistic | z = beta/SE, χ² = Σ (uₖᵀz)² / λₖ, df = k | identical |
| fastBAT | in the same run, LD pruned at r² > 0.9, saddlepoint p value | same pruning (float64 LD), exact p value |
| ACAT | `mbat_ACATO`, with a special case for p < 1e-16 (still imprecise for 1e-16 < p < 1e-14) | exact, without cancellation |
| Genes with 1 SNP | skipped in window mode (the gene's first and last SNP are the same, and the code treats that as an empty gene) | scored |
| Genes > 10,000 SNPs | v1.94.1: skipped (fastBAT: > 20,000). In the current source only a warning | scored, no limit |
| Custom SNP sets | `--mBAT-set-list`: in the official binary **1.95.4** (website, built 2026-10-13), not in 1.94.1 (GitHub release 2022, bioconda) | the reason the pipeline has its own implementation |

**Conclusion:** the mBAT mathematics are the same, which the comparison in [validation.md](validation.md#mbat-against-gctas-native---mbat-combo) confirms (Spearman 1.0). fastBAT differs only in the p-value method (exact instead of saddlepoint) and in float precision at the pruning cutoff. The main algorithmic difference is the decomposition of large sets: GCTA always decomposes the full `n × n` matrix, so a TOM/Hi-C set with 43,537 SNPs would need a 7.6 GB float32 matrix and O(n³) time.

**Run time, GCTA native against the pipeline of 2026-11-12** (PGC2, whole genome, 2026-11-13; GCTA with 16 threads on exbio-cpu; the pipeline tasks then still ran GCTA fastBAT + the R driver with 8 CPUs, and include the 1-SNP genes and the genes above 10,000 SNPs that GCTA skips):

| Window | GCTA: wall / CPU time | Pipeline task 2026-11-12: wall (fastBAT + R) / of it R step / CPU upper bound (8 × wall) |
|---|---|---|
| 0 kb | 27 min / 5.4 h | 25 min / 8.5 min / 3.3 h |
| 10 kb | 30 min / 6.4 h | 39 min / 11.5 min / 5.2 h |
| 50 kb | 64 min / 15.1 h | 56 min / 22 min / 7.5 h |

The 2026-11-14 chain (MBAT_COMBO_GWAS_CONVERTER once + MBAT_COMBO) is much faster than both; see the table in Step 2.

### History: the GCTA fastBAT step (2026-11-10 to 2026-11-14)

Until 2026-11-14 P_fastBAT came from GCTA 1.94.1 (bioconda) `--fastBAT --fastBAT-set-list`, run inside MBAT_COMBO. What it took, and what was learnt:

- `annot_to_gcta_setlist.py` wrote the `.annot` as set lists, restricted to GWAS SNPs (`--ma`), in chunks of at most `--mbat_fastbat_max_entries` (default 80,000) SNP–set entries, because GCTA allocated an LD matrix for all entries of a set list (n² × 8 bytes; 80,000 entries ≈ 51 GB).
- `gcta64 --freq` + `mbat_combo_gwas_converter.py fill-freq` filled missing GWAS frequencies from the panel first.
- The panel and `.ma` were cut once per task with `plink --extract --keep-allele-order --make-bed` (~45 s, ~18 GB on the full panel).
- `fastbat_run.py` ran each chunk single-threaded, `task.cpus` in parallel (`xargs -P`), and bisected a chunk that aborted with `std::bad_alloc` (a set whose SNPs all fail GCTA's frequency check) to skip only those sets (`*.fastbat_failed_sets.txt`, 15–24 genes per task).
- GCTA 1.94.1 silently ignored sets with more than 20,000 SNPs (only a log warning): 17 Hi-C+eQTL+TOM Cortex genes had no result.
- The whole task took 25–56 min with a peak of 23–47 GB (PGC2, 2026-11-12), most of it GCTA.

The scripts are kept for reference in `results_manual_test/mbat_validation/fastbat_python/removed/`.

### History: the R driver (`mbat_combo_fork.R`, 2026-11-10 to 2026-11-13; the lessons still apply)

   Measured on task mbat_555978 (SCZ daner, 2026-11-10): on 257 sampled genes (14 of them through the SVD path) the new driver with 8 workers matched the old serial one exactly in genes, SNP counts, top SNPs and eigenvalue counts, and in P_mBAT / P_mBATcombo to < 4e-14 relative, in 1 min 56 s instead of 54 min 50 s (both on the full panel). The whole task (44 985 genes, 7.9M SNP-gene pairs, cut panel, 8 workers) took **7 min** with a peak of **19 GB** (sum of PSS over all workers).

   Memory with forked workers: R's garbage collector writes to every page it marks, so each worker slowly copies the parent's whole R heap. The first version (per-gene data frames, full `bim`/`.ma` tables, BEDMatrix reading the 5–25M variant names as column names) had a 9 GB parent and peaked at 66 GB, which got one task killed for running out of memory at the 64 GB limit. The fix was to keep only the used rows and columns, store the pairs as integer vectors with per-gene offsets, open BEDMatrix with `n`/`p` so it reads no names, and call `gc()` before forking.

   Monomorphic SNPs: a SNP that is monomorphic in the 503 panel samples (or has missing genotypes) gives `NA` in `cor()`, and `eigen()` then stops the whole script. The original driver has the same failure. In the first SCZ run with the speedup, 6 of 7 tasks failed on it. Such SNPs are dropped before the LD step since then, and an error in one gene is logged and skips only that gene.

   Gene chromosome: an eQTL/Hi-C set can hold SNPs on other chromosomes than its gene (e.g. ENSG00000265566 on chr17 with 144 of its 145 SNPs on chr11). The driver used to take the chromosome of the set's first SNP, so such genes (with TOM 2,341–2,684 per PGC2 task) got no Start/End, and `mbat_combo_output_converter.py`, splitting on any whitespace, shifted the row, which MAGMA's `--meta` in GENE_META rejected. Since then the chromosome comes from the gene annotation, and the converter reads tabs and fills missing positions from the annotation.

   Gene set: only genes of `gene_annotation.tsv` are scored, the same set PascalX scores (`load_genome`). The `.annot` also has chrX, MT and PAR (`ENSGR…`) genes, which the autosome-only annotation lacks; trans-eQTL/Hi-C SNPs on autosomes gave them an mBAT score without a position (up to ~90 per SCZ task), and MAGMA's `--meta` rejected those rows. MAGMA's own output only has chromosomes 1–22, so it does not score them either.

   Before the speedup the R step of a task was estimated at one to several days, beyond the 20 h `process_long` limit.

---

## Side-by-side comparison

| | PascalX | mBAT-combo |
|---|---|---|
| **GWAS input** | Normalized (SNP + P only) | Raw GWAS (needs beta, SE; freq taken from the panel if missing) |
| **Reference panel** | PascalX `.db`/`.idx.gz` (built from the PLINK panel) | PLINK `.bed/.bim/.fam` (1000G EUR), only the set SNPs read |
| **SNP-to-gene** | Pipeline `.annot` (`mapping`, default) or own window (`native`) | Pipeline `.annot` (explicit sets) |
| **LD computation** | Internally in PascalX (per gene) | own `.bed` reader, one LD per set for fastBAT and mBAT (`mbat_combo.py`) |
| **Statistical test** | chi-squared mixture (eigenvalue-weighted) | ACAT(P_fastBAT, P_mBAT); P_fastBAT is a chi-squared mixture too (exact inversion) |
| **Effect sizes used** | No | Yes (z = beta/SE for P_mBAT) |
| **Runs** | One per trait × mapping | MBAT_COMBO_GWAS_CONVERTER per GWAS, MBAT_COMBO per trait × mapping |
| **Memory** | High: every worker holds its own copy of GWAS + mapping (see [resources_and_troubleshooting.md](resources_and_troubleshooting.md#pascalx)) | Moderate: 10.8 GB `.ma` build (once per GWAS), 4.7–12.7 GB MBAT_COMBO; 24 / 32 GB requested |
