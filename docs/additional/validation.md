# Validation

This page answers two questions: do the pipeline's results agree with the original tools, and are they plausible? It covers what has been tested, what came out, and what is still open.

Every entry names the date and the data set.

## Summary

| Component | Compared with | Result | Status |
|---|---|---|---|
| TOM (CALCULATE_TOM) | nMAGMA's R/WGCNA script | identical 25,662 pairs, TOM correlation 1.0 (max diff 6.6e-14) | ✅ identical |
| PascalX `mapping` mode | PascalX `native` mode with the same window | gene scores r = 1.0 | ✅ identical |
| mBAT statistics of the former R driver (vendored `ACATO`, `mbat_SVD`, `allele_flip_gwas_beta`; replaced 2026-11-13) | the authors' own example output (mBAT.combo repo, Chr22) | 386/386 genes: No.SNPs, TopSNP, No.Eigenvalues identical; P < 1.2e-13 relative | ✅ identical |
| mBAT speedup (R step) | original serial driver | PGC2 positional, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex: 1,880/1,880 genes identical each (280 via SVD per task; 155 / 130 cross-chromosome); P < 1.2e-11 relative | ✅ identical |
| mBAT Python driver `bin/mbat_combo.py` (clean-room, 2026-11-13) | the R driver's output genome-wide (PGC2 0 / 10 / 50 kb, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex) and GCTA 1.95.4 `--mBAT-set-list` | 242,365 genes: genes, No.SNPs, No.Eigenvalues, P_fastBAT, positions, TopSNP (except ties) identical; P_mBAT ≤ 1.4e-11 relative; P_mBATcombo differs only by the deliberate ACAT fix; + 4 genes the R run lacked (SVD fallback) | ✅ identical |
| mBAT-combo of the pipeline as a whole | GCTA's native `--mBAT-combo` (official implementation), PGC2, 0/10/50 kb | Spearman 1.0; identical significant genes (634 / 1,073 / 1,283); No.SNPs and No.Eigenvalues identical except ≤ 4 genes | ✅ equivalent |
| fastBAT in parallel (GCTA era, until 2026-11-14) | serial GCTA run | No.SNPs, Chisq, TopSNP identical; P ≤ 8e-6 relative (GCTA's own variation between thread counts) | ✅ (history) |
| fastBAT in Python `bin/mbat_combo.py` (clean-room, 2026-11-14) | GCTA 1.94.1 (pipeline 2026-11-12) and 1.95.4 genome-wide (5 PGC2 tasks); GCTA black-box tests; 50-digit mpmath references for the p value | same genes, No.SNPs, filtering and pruning (Chisq identical for 99.6–99.9 % of genes; the rest are LD pairs within float rounding of the cutoff); P_fastBAT exact instead of GCTA's saddlepoint approximation (median 0.004–0.0075, max 0.067 in −log10 p at equal pruning); + 17 Cortex genes > 20,000 SNPs (= GCTA 1.95.4) | ✅ equivalent, deliberate p-value fix |
| Methods among each other | MAGMA ↔ PascalX ↔ mBAT, 77 analyses | median ρ 0.79–0.91, no outliers | ✅ plausible |
| nMAGMA paper | numbers of significant genes in the paper | 91–100 % with Hi-C; 78 % for positional only | ⚠️ gap explained, see below |

## Changes that alter results on purpose

The following changes make the results differ from the original code. Each one is a fix, not a side effect:

| Change | Effect | Why |
|---|---|---|
| mBAT drops SNPs that are monomorphic in the panel | genes with such SNPs now get a score | the original driver crashed on them (`eigen()` with NA); GCTA drops them too |
| mBAT takes the gene's chromosome from the annotation | positional: 0 genes; eQTL+TOM / Hi-C+eQTL+TOM (PGC2, 2026-11-13): **2,684 / 2,341 genes** whose first SNP lies on another chromosome | eQTL/Hi-C/TOM sets can hold SNPs on other chromosomes (TOM passes on the SNPs of a co-expression partner). The old driver then found no Start/End for the gene, so it either produced no result or a row without a position |
| mBAT scores only genes in `gene_annotation.tsv` | 0–200 genes fewer per task (chrX, MT, PAR) | the same gene set as PascalX; MAGMA `--meta` rejected rows without a position |
| Sets without a usable SNP are not scored (before 2026-11-14: fastBAT skipped sets that failed GCTA's frequency check) | 10–28 genes per task (the same genes) | mBAT applies the same 0.2 cutoff, so these genes would have no result anyway; now logged by `mbat_combo.py` |
| fastBAT: exact p value (Python fastBAT, 2026-11-14) | every gene with 2+ SNPs: P_fastBAT median 0.004–0.0075, at most 0.067 in −log10 p (same SNPs); P_mBATcombo median 0.002–0.0035; P < 2.5e-6: 4–12 genes per task change for fastBAT (mostly newly significant), 0–5 for mBAT-combo, all near the threshold | GCTA uses the Barndorff-Nielsen saddlepoint approximation (black-box test), which is 1–16 % off; the new value matches 50-digit references to ~1e-13. **Decision 2026-11-14: keep the exact value** (not GCTA-compatible on purpose, same line as the exact ACAT) |
| fastBAT: no set-size limit (2026-11-14) | Hi-C+eQTL+TOM Cortex: **17 genes** with 20,401–28,611 SNPs now scored (mBAT-combo, fastBAT, mBAT), e.g. RBFOX1, CLTC; equal to GCTA 1.95.4 (No.SNPs identical, P_mBAT ≤ 1.5e-4, P_fastBAT ≤ 0.039 in −log10 p) | GCTA 1.94.1 `--fastBAT` ignored sets with more than 20,000 SNPs |
| fastBAT: pruning in float64 LD (2026-11-14) | 0.1–0.4 % of genes (45–201 per task) get a different Chisq_fastBAT than in the 2026-11-12 GCTA run; all but one have an LD pair within 1e-5 of r² = 0.9 | GCTA's float32 LD rounds such pairs differently, and differently between runs |
| fastBAT: P_fastBAT with full precision in ACAT (2026-11-14) | P_mBATcombo of every gene changes in the 6th digit and beyond | GCTA printed P_fastBAT with 6 significant digits |
| fastBAT drops SNPs monomorphic in the panel or with missing genotypes (2026-11-14) | 0 genes in PGC2 (1 monomorphic SNP, no missing genotypes in the EUR panel) | GCTA kept them (a monomorphic SNP added its χ² with eigenvalue 0, inflating the statistic); now the same SNPs as mBAT |
| TOM β with the sign check, fixed for 3 tissues | Cortex, Hippocampus, Small Bowel | PyWGCNA chose β = 1 (see [mapping_strategies.md](mapping_strategies.md#soft-thresholding-power-tom_beta)) |
| Hi-C uses the BIM's SNP ids | more Hi-C SNPs are found | ids built from A1/A2 missed SNPs |
| mBAT: tied eigenvalues kept together at the cut (2026-11-14) | GWAS with very rare SNPs (T2D Mahajan: ~1,000–1,200 genes per task, k +2 median, P_mBAT up to 0.82 in −log10 p; no change in significant genes); SCZ: 0 genes | panel singletons give many equal eigenvalues (1 + 1/(N−1)); a cut inside that group made P_mBAT depend on the eigensolver (GCTA, R and numpy gave three values) |
| mBAT: exact ACAT (Python driver, 2026-11-13) | P_mBATcombo < ~1e-14: **25 / 51 / 54 / 40 / 35 genes** (PGC2 0 / 10 / 50 kb, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex) change by more than 1 % (at most 0.22 in −log10 p); 916–1,748 genes per task with P_mBATcombo up to ~4e-4 change in the last digits (absolute ≤ 1e-15) | the R `ACATO()` computed `tan((0.5 − p)π)` and `1 − pcauchy(T)` in double precision, which loses up to 66 % below ~1e-14 (floor ~6.7e-16); GCTA 1.95.4 has the same input-side error. The new value equals a 400-digit mpmath ACAT of the two component p values to < 7e-15 |
| mBAT: one TopSNP on exact ties (Python driver, 2026-11-13) | 122–148 genes per task; before `c("a","b")` | the first SNP in panel order (chromosome, position) is written; text column only. For 2 cross-chromosome ties (Hippocampus) this is not the SNP the R list named first |
| Baselines `minp` / `meanchi2`: stable tail formulas (2026-11-16, code review C1) | every gene whose smallest SNP p is below ~1e-15: before it got **p = 1e-300** (one SNP with p = 1e-20 → 1e-300), now its true value (1e-20 → 1e-20; `minp` with 3 SNPs → 3e-20). Larger p unchanged to ~1e-15 | `1-(1-p)^n` and `Φ⁻¹(1-p/2)` subtract p from 1 and lose it below ~1e-16; now `-expm1(n·log1p(-p))` and `chi2.isf(p, 1)` |
| eQTL `eqtl_tss_thresh` on the absolute distance (2026-11-16, H1) | only rows with `eqtl_tss_thresh`: upstream eQTLs farther than the limit are now dropped (a −1,000,000 bp eQTL passed a 10,000 bp limit) | GTEx `tss_distance` is signed (upstream < 0) |
| Hi-C `hic_max_interaction_distance` order-independent, trans dropped (2026-11-16, H2) | only rows with `hic_max_interaction_distance`: reverse-ordered far contacts and all interchromosomal contacts are now dropped | distance was `end2 - start1`, negative for reversed anchors; now the span `max(end1,end2) - min(start1,start2)` (= the old value in forward order) and `chrom1 == chrom2` |
| New analysis ids (2026-11-16, code review C3/C4/A-M5, decision E2 (b)) | no number changes, but every id and result file name changes; the first run recomputes everything | ids now hash every setting by name and the full file paths, 12 hex digits ([usage.md](../usage.md#analysis-ids)) |
| PascalX `mapping` mode without the gene body (2026-11-16, C2, E1 (a)) | rows with eQTL / Hi-C / TOM: gene-body SNPs that the mapping does not contain are no longer added; trans SNPs stay out but are counted | PascalX `joint=True` default ([scoring_methods.md](scoring_methods.md#pascalx-scores-cis-snps-only-code-review-c2-2026-11-16)) |
| fastBAT / mBAT / mBAT-combo drop palindromic SNPs with MAF > 0.4 (2026-11-16, M1/A-M2, E6 (a)) | 0.95–1.84 % of the GWAS SNPs (T2D, PGC1, PGC2) | strand and so the sign of z cannot be resolved ([scoring_methods.md](scoring_methods.md#palindromic-snps-in-fastbat-and-mbat)) |
| GWAS rows with impossible values dropped (2026-11-16, H4/A-H1, E4 (a)) | 0 rows in the 5 example GWAS (scan in the step-2 section below); other files lose only rows that had no valid value | p outside [0, 1], infinite effects etc. reached the scores (beta = inf gave P = 0) |
| Hi-C anchors 0-based half-open (2026-11-16, code review M3) | Hi-C rows: a SNP exactly on an anchor start no longer joins that anchor; 4,972 of 25,063,419 EUR panel SNPs (0.02 %) lie on a 5 kb bin border and were in both neighbouring bins | BEDPE/cool `[start, end)` vs 1-based BIM: `start < pos ≤ end` ([mapping_strategies.md](mapping_strategies.md#hi-c)) |
| chrX genes in positional and Hi-C mappings (2026-11-16, M2) | positional / Hi-C rows: chrX genes (2,392 in GENCODE v19) are now mapped and scored by MAGMA and the baselines when the GWAS has chrX SNPs; PascalX / mBAT unchanged (autosomes only) | GTF `X` and BIM `23` never matched ([mapping_strategies.md](mapping_strategies.md#positional)) |
| mBAT: SVD fallback via the Gram matrix (2026-11-13) | 16 genes in 26 SCZ tasks get a result instead of none | LAPACK `dgesdd` sometimes does not converge ("error code 1"); the new path gives GCTA's value exactly (ENSG00000253322: 57 eigenvalues, P_mBAT 0.068679) |

The mBAT changes are described in detail in [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md#step-3--mbat-quadratic-form--acat-combine-mbat_combopy).

## Code review 2026-11, step 1 (2026-11-16)

Fixes of the clear bugs from the Codex review (plan and raw reports: `test_results/codex_review_2026-11/`, git-excluded).
Each was checked with a small fixture (scratchpad scripts, 2026-11-16); result-changing ones are also in the table above.

| Item | Fix | Test (fixture → result) | Rerun needed |
|---|---|---|---|
| 1a C1 baselines | `minp`: `-expm1(n·log1p(-p_min))`; `meanchi2`: `chi2.isf(p, 1)` (`bin/mean_snp_pvalue.py`) | one SNP p = 1e-20 / 1e-16 / 1e-5 / 0.3 → the same p for minp, meanchi2 and fisher; minp(1e-20, .5, .5) = 3e-20; minp(0.1, .5, .5) = 0.271 | all `baseline-minp_*`, `baseline-meanchi2_*` |
| 1b H1 eQTL distance | `abs(distance) <= eqtl_tss_thresh`, distance and p parsed as numbers (`bin/eQTL-mapping.py`) | distances −1,000,000 / −500 / 800 / 20,000 with limit 10,000 → only −500 and 800 kept | rows with `eqtl_tss_thresh`: none of the 8 `assets/samplesheet*.csv` sets it |
| 1c H2 Hi-C distance | `filter_interaction_distance()` in `bin/hic_utils.py` (BEDPE and cool): span = outer edge to outer edge, trans contacts dropped when a maximum is set (count logged to stderr) | 4 contacts, limit 10 kb: forward 1 Mb, reversed 1 Mb, trans, 2 kb cis → only the 2 kb cis contact kept; without a limit all 4 | rows with `hic_max_interaction_distance`: none of the 8 sheets sets it |
| 1d H3 Hi-C SNP ids | `generate_annotation` no longer replaces `_` by `:` | `rs_id_1` stays `rs_id_1` | none (EUR BIM ids have no `_`) |
| 1e A-H3 mBAT frequency | `prepare_ma.py` orients a tagged frequency (`FREQ_A1`, Ricopili `FRQ_U_*`) **per row**: kept if its allele column equals the effect allele, `1 - freq` if it equals the other allele, NA otherwise; if the tagged allele column does not exist, the frequency is dropped with a warning (`mbat_combo.py` then takes the panel frequency) | `EFFECT_ALLELE`+`FREQ_A1` (Codex case) → 0.25 kept, row with effect = A2 → 0.75; `OR_A2`+`FREQ_A1` → 0.75 (as before); `FRQ_U_*` without an A1 column → NA. The 5 GWAS files in `assets/*.csv` (AFib, PGC1, PGC2 daner, CLOZUK, T2D) resolve to the same orientation as before | none |
| 1f H7 report cache | bundle key = folder + mtime of `meta.json` **and every `*.parquet`** + `data.py`; the parameter is no longer `_`-prefixed (Streamlit ignored it); `Bundle.revision` is passed to the view caches (`set_stats`, `coverage_table`, `table`, `_suggestions`) | rewriting a parquet without touching `meta.json` changes the key; Overview / Compare / Reference / Gene lookup render on the T2D bundle | none, restart the app |
| 1f M8 Spearman | pairs ranked within their shared genes (`stats.spearman`; fast path when there is no NaN) | 10 identically ordered shared genes + 100 extra → 1.0 (was 0.88) | none |
| 1f M9 lambda GC | `_chisq_from_p` uses `inv_cdf(p/2)²` (lower tail) | p = 1e-20 / 1e-16 no longer raise; median p = 0.5 → λ = 1.0 | none |
| 1g H15 eQTL empty | clear `ERROR` when no pair survives the filters, the b38 lift, or the panel match (was `KeyError: 0`) | p threshold 1e-9 → exit 1 with file and thresholds | none |
| 1g M15 MultiQC | both generators exit with the function's status; `multiqc` call with `check=True` and a correct `-c` argument; `glob` fix in the mapping script | no manifest match / missing file → exit 1 (was 0) | none |
| 1h H14 GitHub workflow | `template-version-comment.yml`: least-privilege `permissions`, `persist-credentials: false`, version validated by regex and passed via `env` | YAML parses | none |

## Code review 2026-11, step 2 (2026-11-16)

The principle questions E1–E8 of the plan (`test_results/codex_review_2026-11/MASSNAHMENPLAN.md`), with the user's decisions. Tests: the four Codex mBAT harnesses and `synthetic_core.py` rerun unchanged against the new code, plus `test_step2.py` (scratchpad, 2026-11-16), 36/36 checks passed.

| Item | Decision | Change | Test (fixture → result) | Rerun needed |
|---|---|---|---|---|
| E1 C2 PascalX SNP sets | (a) | `joint=False`; trans SNPs left out, warned and listed in `<id>.trans_snps.tsv` (PASCALX gets the panel `.bim`) | vendored selector: `body,cis` → `cis`; 2 cis + 1 trans → NSNPS 2, one trans row | PascalX, rows with eQTL / Hi-C / TOM |
| E2 C3, C4, A-M5, H16 ids | (b) | `sigOf()` / `sigId()`: named fields, `<none>` for empty, full paths, 12 hex digits; meta parts keyed by GWAS path + N + mapping; collision check of every id; `[A,A]` rejected; meta assembly asserts one result per part | Codex cases: `/a/tissue.tsv` vs `/b/tissue.tsv`, p = 1 vs TSS = 1, meta parts A vs C, the `ma_3a460a` pair → all different ids now; same study in two meta rows → shared part | **everything** (new ids) |
| E3 C5, H11 columns | (a), with stops instead of guesses | unset GWAS / eQTL indices are left out of the command; header detection stops on two candidate columns, on one column used twice, and with a clear message when nothing fits; schema: GWAS 1-based, eQTL 0-based | no index + standard header → runs (was `invalid int value: 'null'`); unknown header → "set --chr_col"; `POS` + `BP` → stops, `--pos-col` resolves; GTEx `pval_nominal` + `pval_beta` → stops until `eqtl_pval_col`; the 5 real GWAS headers (AFib, CLOZUK, PGC2, PGC1, T2D) resolve to the same NORMALIZE columns as before | none |
| E4 H4, A-H1 invalid values | (a), stop above 1 % | `RowFilter` in `snp_matching.py`, used by NORMALIZE and PREPARE_MA; `--gwas_max_invalid_fraction` 0.01; NORMALIZE stops when nothing matches the panel; `mbat_combo.py` drops non-finite z, `mbat_to_genesout.py` rejects p outside [0, 1] | 1 of 200 rows p = 1.2 → dropped, run continues; 10 of 200 → stop; Codex `invalid_prepare` (beta = inf, SE = inf, P = 2, P = −0.1, POS = 500.9) → 6 of 7 rows invalid → stop (was exit 0 with P = 0) | none for the example GWAS: AFib (34,740,186 rows), CLOZUK (8,171,061), PGC2 daner (10,172,956), PGC1 (9,898,078), T2D Mahajan (23,465,132) have **0** invalid positions, p values, effects, SEs and frequencies and 0 missing p (scan 2026-11-16) |
| E5 A-M3, A-M1 failed genes | (b), stop above 1 % | `<id>.gene_status.tsv` (skipped / failed with reason), `--mbat_max_failed_fraction` 0.01; non-finite p = gene error; exact limits outside double range | Codex `partial_failure` (every multi-SNP gene raises) → status table lists it, exit 1 (was exit 0); `wchisq_sf([1,1], 1e-155)` = 1 (was 0), `1e160` → 0; Codex tiny-z CLI (beta = 1e-78) → P = 1 (was P_fastBAT = 0); accuracy bank (80 + 20 + 25 spectra) identical to before | none |
| E6 M1, A-M2 palindromic | (a), as a parameter | `--mbat_ambiguous_maf` 0.4 (0 = LDSC-like all, 0.5 = off) | A/T with GWAS MAF 0.5 or panel MAF 0.45 dropped, MAF 0.2 kept; measured share 0.95–1.84 % ([scoring_methods.md](scoring_methods.md#palindromic-snps-in-fastbat-and-mbat)) | mBAT-combo, fastBAT, mBAT |
| E7 A-H2, A-M6, M12 panel | (a) | `bfileTrio()`: `bfile_dir` must hold exactly one complete trio, all tools get the same files; `load_reference()` stops on an id naming two variants, `mbat_combo.py` on a duplicated id used by the GWAS | Codex `duplicate_ids` → stop with message (was exit 0 with the wrong genotype); EUR panel: 25,063,419 SNPs, 0 duplicated ids, one trio | none |
| E8 M5 samplesheet gaps | (a) | one of `pos_window_up/down` → stop; no mapping → stop; settings without their mapping → warning | not run (Groovy; `nextflow lint` passes) | none |

**Not tested by execution:** the Groovy parts (ids, `checkSamplesheet()`, `bfileTrio()`, meta assembly) can only run inside Nextflow; they passed `nextflow lint`, and the id formulas were reproduced in Python. The next pipeline run is their test.

## Code review 2026-11, step 3 (2026-11-16)

Smaller robustness and report fixes of the plan (`test_results/codex_review_2026-11/MASSNAHMENPLAN.md`, step 3).
Tests (scratchpad, 2026-11-16): `test_step3_mapping.py` 13/13 (Hi-C env), `test_step3_prune.py` 2/2 (mBAT env),
`test_step3_report.py` 11/11 (report env), `test_step1_hic.py` 2/2; `nextflow lint` 28 files without error; the
app smoke test (`report_app/tests/smoke_test.py`) ALL OK on `results_t2d/report_data` and the Codex synthetic bundle. The
step-1/2 tests were rerun against the new code: `test_step2.py` 36/36, the four Codex mBAT harnesses and
`synthetic_core.py` / `synthetic_extra.py` give the same output as before the step-3 changes (only timestamps and
traceback line numbers differ).

| Item | Change | Test (fixture → result) | Rerun needed |
|---|---|---|---|
| M3 Hi-C borders | `map_hic_to_genes_and_snps`: SNP in anchor when `start < pos ≤ end` | anchor `[100000, 100100)`: SNPs at 100000 / 100001 / 100100 / 100101 → only 100001 and 100100 | Hi-C rows (0.02 % of the panel SNPs on 5 kb borders) |
| M2 chromosome X | `clean_chr()` (PLINK codes X 23, Y 24, XY 25, M/MT 26, case and `chr` ignored) used by positional mapping and NORMALIZE / eQTL; Hi-C `ensure_chr()` gives `chr23` for `X`, `chrX`, `23` | BIM `23` + GTF `chrX`: positional and Hi-C map the chrX gene (was none) | positional / Hi-C rows (chrX genes for MAGMA and baselines) |
| H9 GTF as input | MERGE and TOM_MAPPING get the GTF as a `path` input (was `params.gtf_file` read from the task) | MERGE with `.gtf.gz`; `nextflow lint` | none (new ids rerun these anyway) |
| M4 compressed / other formats | samplesheet schema: `hic_path` must end in `.bedpe`, `.bedpe.gz`, `.cool` or `.mcool` (all 6 sheets pass); chunk runner: `.cool` / `.mcool` passed whole to `hic_mapping.py`, `.bedpe.gz` read with gzip, all columns kept; `hic_file_format()` stops on other suffixes; Hi-C accepts `.gtf.gz` (also exon anchors); TXT gene list unpacked (was a tuple); TOM_MAPPING opens `.gtf.gz` | the same 2 contacts as `.bedpe`, `.bedpe.gz` with header, 7 columns without header, a leading extra column (indices +1), `.cool` → identical mapping; `.txt` → stop; TOM and MERGE with `.gtf.gz` | none |
| A-M4 mBAT pruning memory | `fastbat_prune` in two passes over the 256-row blocks (edge counts, then drops), no edge list | 900 random sets (n 1–700, dense LD, exact duplicates, r² 0.5 / 0.9 / 0.99): keep masks identical to the old code. All pairs in LD: n = 3,000 / 6,000 → old 113 / 450 MB (×4), new 43 / 88 MB (×2); extrapolated n = 28,000: ~9.8 GB → ~0.4 GB. Time: equal without LD pairs (6,000 SNPs 0.31 s), +26 % when all are in LD (0.95 → 1.20 s) | none (same result) |
| M17 PascalX native | a window-only row with `pos_window_up` ≠ `pos_window_down` stops the run in `--pascalx_mode native` | Groovy, `nextflow lint` only | none |
| L4 NSNPS / NPARAM | documented ([scoring_methods.md](scoring_methods.md#which-genes-each-method-scores)), values unchanged | – | none |
| M13 manifest CSV | `gwas_phenocode` only `[A-Za-z0-9._-]` (`a:b` and `a/b` gave the same folder name), `gwas_label` no `,` or `"`; manifest fields with `,` / `"` are CSV-quoted (`csvField()`) | the 6 sheets in `assets/` pass the new pattern; Groovy part `nextflow lint` only | none |
| H8 equal mapping labels | `build_report_data.py`: mappings with the same label get the differing settings appended (`U0D0 EQTL Cortex (eqtl_pval 0.01)`), else their id | 0.05 vs 0.01 → two labels | report bundle |
| M10 run without genes | `Bundle.run_scores` returns an empty frame (was KeyError) | – | none |
| M11 rsID SNPs in the locus plot | BUILD_REPORT_DATA gets `--bim_file` and writes `snp_positions.parquet` for mapped SNPs whose id is not `CHR:POS:…`; `locus.snp_positions(lookup=)` places them | `rs1`, `rs2`, `1:100:A:G`, unknown `rs9` → 3 placed, `rs9` dropped; EUR ids are all `CHR:POS:…` → no file | report bundle (with `--report_snp_lists`) |
| M21 chance band | Reference plot: the band is labelled "median gene pool" when the points have different gene pools; draws capped at the pool size; the tooltip p-values were already per point | legend label in both cases | none |
| MultiQC | own MultiQC generators (`GENERATE_MAPPING_MULTIQC`, `GENERATE_GENE_SCORE_MULTIQC`, `bin/generate_*multiqc*.py`) removed; MULTIQC writes the nf-core default report (versions, parameters, methods) to `multiqc/multiqc_report.html`; MultiQC-only helpers left `bin/utils.py`. nf-core: MultiQC is no MUST, only a default template feature; lint lists `assets/multiqc_config.yml` as a file that *should* exist (pages saved in `docs/nf-core_docs/`, git-ignored) | `nextflow lint`; `test_step3_report.py` imports `bin/utils` | none (no scores change) |

## Code review 2026-11, step 4 (2026-11-16)

Documentation corrections of the plan (step 4). No result changes; one CLI help text and one docstring in
`bin/mbat_combo.py` were corrected along with the docs (changes the task hash only, the new ids rerun everything anyway).

| Doc | Correction |
|---|---|
| [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md) | "strand does not matter" narrowed: palindromic SNPs are matched as given, ambiguous ones dropped (E6); a tagged frequency header does not choose the effect allele, frequencies oriented per row (1e); invalid-row rules (E4); `.bed` rows < 65 apart are read with the run (not "never read"); `--eigen-tie-tol 0` still keeps exactly equal eigenvalues together (help text fixed); the `wchisq_sf` error bound is stated for the test bank, plus the underflow below ~1e-308; `gene_status.tsv` and the 1 % stop (E5); truncation "identical" to GCTA except the tie extension; `ext.args` of MBAT_COMBO complete |
| this page | "Run the new module chain … untested until the next run" marked done (2026-11-14 run); the two "next `-resume`" notes updated for the new ids |
| [scoring_methods.md](scoring_methods.md), AGENTS.md | missing-genotype exclusion of mBAT: already listed (step 2), checked |
| [output.md](../output.md) | 12-hex ids; baseline outputs `mean_snp_pvalue/baseline-<method>_<id>.genes.out`; `pascalx_<id>.trans_snps.tsv`; `mbat_<id>.gene_status.tsv`; GENE_META directories; NSNPS/NPARAM note. FastQC template remains and the MultiQC `by_tool` output were already gone (step 3) |
| [nf_core_specifications.md](../nf_core_specifications.md) | audit part 1 worked in ("audit 2026-11-16"): `main` or `master`; version topics SHOULD, MultiQC exception; module granularity SHOULD; library vs local-module scope; label lint warning; `when` transition; subworkflow comments SHOULD; config scope and `def` in closures; test data not only in nf-core/test-datasets; tests outside the author's cluster with snapshots; new section 6 (release review, component review, lint checks, lint writes files, parameter types); checklist split into MUST and recommended |
| [usage.md](../usage.md) | samplesheet table: eQTL TSS filter on the absolute distance, Hi-C formats, `hic_max_interaction_distance` rule |

### Status of the whole review

| Step | Status |
|---|---|
| 1 clear bugs (1a–1h) | done, tested (section step 1) |
| 2 principle questions (E1–E8) | done, tested (section step 2); Groovy parts only `nextflow lint`, their test is the next run |
| 3 robustness and report | done, tested (section step 3) |
| 4 docs | done (this section) |
| 5 one rerun of everything | open: the user starts it (new ids, so every task runs) |
| 6 nf-core | open: 5 principle questions (N1–N5) first |

## mBAT against the authors' code

**Source:** [Share-AL-work/mBAT.combo](https://github.com/Share-AL-work/mBAT.combo), last commit `5cfac52` from 2022-07-14, version 0.0.0.9000, no licence. This is the R prototype by the authors (Ang Li).

What the repo provides:

- **The statistical functions** `ACATO`, `mbat_SVD` and `allele_flip_gwas_beta`. They were **identical** in the former `bin/mbat_combo_fork.R` (removed 2026-11-13 for licence reasons, copy in `results_manual_test/mbat_validation/mbat_combo_fork.CURRENT.R`); only comments are missing (checked with a diff on 2026-11-13).
- **A driver `mBAT_combo()`.** It cannot run as published:
  - it uses an undefined `gene_pos`;
  - it overwrites the `gene_annotate` argument with a table without column names;
  - it writes its result only after `return()`, so it never writes it.

  It also needs precomputed per-gene LD matrices from GCTB (`.ldm.full`), and it assigns SNPs only through a window of ±50 kb. We therefore use only the functions, not this driver.
- **Example data with the expected result** (`inst/extdata`): LD for 433 genes on Chr22, a GWAS, the fastBAT output, and `mBAT_R_Chr22.txt` with 386 genes.

**Reference test (2026-11-13):**

- **Setup:** `results_manual_test/mbat_validation/upstream_example.R` loaded the functions directly from the then `bin/mbat_combo_fork.R` and feeds them the authors' example data. It follows the steps of their driver one to one.
- **Result:** for all 386 genes, No.SNPs, TopSNP and No.Eigenvalues are identical, and P_fastBAT is identical. Chisq_mBAT, P_mBAT and P_mBATcombo differ by at most 1.2e-13 relative.
- **One extra gene:** the test scores FAM230A as well. The published result does not contain it, probably because the authors' window mapping does not assign it.

**What this test does not cover:**

1. **The LD source.** The authors read LD that GCTB precomputed (float32). We compute `cor()` from the PLINK genotypes (float64). Both are Pearson correlations of the genotypes, but they are not compared with each other here.
2. **The overall result against GCTA's native `--mBAT-combo`.** GCTA is the maintained official implementation of the paper. It can only score windows. This comparison is covered by the next section.

## mBAT against GCTA's native `--mBAT-combo`

**Setup (2026-11-13):**

- **Data:** PGC2 (daner, N = 82,315), 1000G EUR panel, the same `.ma` and the same gene annotation as the pipeline.
- **GCTA side:** `gcta64 --mBAT-combo --mBAT-gene-list --mBAT-wind {0,10,50}` with GCTA's defaults (`--diff-freq 0.2`, `--fastBAT-ld-cutoff 0.9`, `--mBAT-svd-gamma 0.9`).
- **Pipeline side:** the pipeline results of PGC2_Positional, PGC2_Positional10kb and PGC2_Positional50kb.
- **Scripts:** `results_manual_test/mbat_validation/run_gcta_native.sbatch.sh` and `compare_native.py`.

**Results:**

| Window | Genes GCTA / pipeline / both | same No.SNPs | Spearman (P_fastBAT, P_mBAT, P_mBATcombo) | median \|Δ −log10 p\| P_mBATcombo | P_mBATcombo < 2.5e-6 GCTA / pipeline / both |
|---|---|---|---|---|---|
| 0 kb | 39,001 / 44,331 / 39,001 | 39,000 | 1.0 / 1.0 / 1.0 | 4e-7 | 634 / 634 / 634 |
| 10 kb | 53,812 / 54,035 / 53,812 | 53,811 | 1.0 / 1.0 / 1.0 | 7e-7 | 1,073 / 1,073 / 1,073 |
| 50 kb | 54,339 / 54,395 / 54,338 | 54,334 | 1.0 / 1.0 / 1.0 | 7e-7 | 1,283 / 1,283 / 1,283 |

**Conclusion:** the pipeline's mBAT-combo is equivalent to the official implementation, including the LD computed with `cor()`. The remaining differences have known causes:

- **Genes only the pipeline scores:**
  - GCTA skips genes with 1 SNP (5,327 at 0 kb, 220 at 10 kb, 54 at 50 kb).
  - GCTA also skips genes with more than 10,000 SNPs ("Maximum limit is 10000"; 2 genes per window).
- **One gene only GCTA scored** (ENSG00000253322, 50 kb). LAPACK `dgesdd` did not converge for it. This is fixed by the Gram-matrix fallback (see the table above), and with it the gene gets GCTA's value exactly.
- **P_fastBAT** differs by more than 0.001 in −log10 p for 28 / 76 / 177 genes (max 0.11). The cause is GCTA itself, in set-list mode versus gene-list mode (LD pruning). P_mBAT differs in at most 3 genes.
- **Very small p values** (< 1e-14): R's `1 - pcauchy()` cannot resolve values below about 6.7e-16 (GCTA reports, e.g., 5.8e-16). This only matters for genes that are highly significant anyway.
- **TopSNP** differs for 3–4 % of genes. It is only a text column: GCTA computes the top SNP's p from beta/SE, the authors' R function takes the p column of the GWAS. When two SNPs are exactly tied, the R function writes `c("a","b")`.

## mBAT against GCTA's `--mBAT-set-list` (custom SNP sets)

**Why:** GCTA's `--mBAT-set-list` runs mBAT-combo on user-defined SNP sets, which is exactly what the pipeline's R step does. The option has been in the GCTA source since March 2023 (commit `334ac66`). It is in the official **GCTA 1.95.4** (website download `gcta-1.95.4-linux-x86_64.zip`, built 2026-10-13), but not in 1.94.1 (the GitHub release from 2022 and the newest version on bioconda), which rejects it as "invalid option".

**GCTA 1.95.4 (official binary; the reference for the genome-wide comparison):** stored under `/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/gcta_1.95.4/unz/gcta-1.95.4-linux-x86_64/gcta64`. It is a static binary with no dependencies. The website blocks script downloads with a JavaScript bot check, so download it in the browser.

**Own build from the GitHub source (2026-11-13, made before 1.95.4 was found):**

- **Source:** GCTA master, commit `c6bbbee` (2025-07-09). The binary still prints "v1.94.1".
- **Location:** `/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/gcta_master_build/`, with `src/`, `env/` and `build/gcta64`.
- **Build environment:** a conda env from conda-forge with `eigen=3.3.7` (the README requires exactly this version), mkl, mkl-include, mkl-devel, cmake, make, gxx 12, boost-cpp, zlib, sqlite, zstd, spectralib and gsl.
- **Build command:** `cmake -DCMAKE_PREFIX_PATH=$ENV -DCMAKE_POLICY_VERSION_MINIMUM=3.5` with `MKLROOT`, `EIGEN3_INCLUDE_DIR`, `BOOST_LIB` and `SPECTRA_LIB` set to the env, then `make`.
- **Running it:** the binary needs `LD_LIBRARY_PATH=$ENV/lib`.

**Inputs:** the same as the pipeline's mBAT step, i.e. the task's cut panel, `panel.ma` and the fastBAT set lists `sets.chunk_*.txt`. GCTA defaults throughout. Scripts: `results_manual_test/mbat_validation/run_gcta_setlist.sbatch.sh` and `compare_setlist.py`.

**Sample (295 genes of PGC2_eQTL_TOM_Hippocampus, sets ≤ 3,000 SNPs), own build against the pipeline:**

- No.SNPs and No.Eigenvalues are identical for 295/295 genes.
- Spearman is 1.0 for P_fastBAT, P_mBAT and P_mBATcombo.
- The median |Δ −log10 p| is below 5e-7.
- The largest difference is 0.04, for ENSG00000101365. That is the R precision floor: the pipeline reports 3.33e-16, GCTA 3.02e-16.

**Same sample with GCTA 1.95.4:**

- **Against the own build:** No.SNPs and No.Eigenvalues are identical for 295/295 genes. The p values differ by at most 2e-5 in −log10 p (float32 rounding), and most of them are identical.
- **Against the pipeline:** the same result as with the own build: Spearman 1.0, median |Δ −log10 p| ≤ 5e-7, and the largest difference is the R floor gene.
- **Run time:** 39 s with 4 threads.

**Genome-wide** (three PGC2 tasks: positional, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex):

- **Job 7269691 (own build):** GCTA aborted with `std::bad_alloc` at the first set whose SNPs all fail its frequency check (ENSG00000224698). The sets of the pipeline's `<task>.fastbat_failed_sets.txt` (20–24 per task) are now dropped first; the pipeline has no result for them either.
- **Job 7269776 (own build):** cancelled after 75 min (4–38 % of the sets done) in favour of the official binary.
- **Job 7269866 (GCTA 1.95.4):** output in `gcta_setlist_v1954/`.

| Task | Genes GCTA / pipeline / both | same No.SNPs / No.Eigenvalues | Spearman (P_fastBAT, P_mBAT, P_mBATcombo) | median \|Δ −log10 p\| P_mBATcombo | P_mBATcombo < 2.5e-6 GCTA / pipeline / both | GCTA run time (16 threads) |
|---|---|---|---|---|---|---|
| Positional | 44,331 / 44,331 / 44,331 | 44,330 / 44,330 | 1.0 / 1.0 / 1.0 | 3.6e-7 | 658 / 658 / 658 | 24 min, 9.4 GB |
| eQTL+TOM Hippocampus | 45,214 / 45,037 / 45,037 | 45,036 / 45,035 | 1.0 / 1.0 / 1.0 | 3.8e-7 | 914 / 914 / 914 | 55 min, 9.6 GB |
| Hi-C+eQTL+TOM Cortex | 44,706 / 44,563 / 44,563 | 44,562 / 44,560 | 1.0 / 1.0 / 1.0 | 4.1e-7 | 1,343 / 1,343 / 1,343 | 11 h 49 min, 17.6 GB |

- **Genes only GCTA scores:** 177 for Hippocampus. They are not in `gene_annotation.tsv` (chrX, MT, PAR), and the pipeline drops them on purpose (table of deliberate changes).
- **Cortex: 143 genes only in GCTA** (evaluated 2026-11-14). 124 are not in `gene_annotation.tsv` (as above). 2 are the SVD-fallback genes the R run lacked (the Python driver has them). **17 were a real gap:** sets with more than 20,000 SNPs (20,401–28,611; e.g. RBFOX1, CLTC, STXBP1), which GCTA 1.94.1 `--fastBAT` ignored with only a log warning. ✅ Fixed on 2026-11-14: fastBAT is computed in `mbat_combo.py` without a size limit, and the 17 genes agree with GCTA 1.95.4 ([fastBAT in Python](#fastbat-in-python-clean-room-replacement-of-gcta---fastbat)).
- **Cortex P_fastBAT:** 52 genes differ by more than 0.001 in −log10 p (21 by more than 0.01, max 0.064), against 1 gene for Positional. They are large sets (median 688 SNPs vs 34 overall). Significant genes are identical (1,343 / 1,343). **Cause (found 2026-11-14):** not the GCTA version. A rerun of the pipeline's fastBAT step with GCTA 1.94.1 reproduces 1.95.4 for every gene (max 1.3e-5); the 2026-11-12 GCTA output itself is not reproducible, mostly at LD pairs within float rounding of the pruning cutoff ([details](#fastbat-in-python-clean-room-replacement-of-gcta---fastbat)).
- **The largest P_mBATcombo differences** (up to 0.06 in −log10 p; 14 / 21 genes above 0.01) are all at the R floor. The pipeline reports 3.3e-16 or 6.7e-16 where GCTA reports, e.g., 3.0e-16 or 5.8e-16.
- **P_fastBAT** differs by more than 0.001 for 1 gene (ENSG00000101082: 0.104 against 0.090). The 2026-11-12 GCTA 1.94.1 run pruned 36 instead of 37 SNPs; every rerun (1.94.1 or 1.95.4, alone or in its chunk) gives 37 SNPs and 0.104 (2026-11-14).
- **P_mBAT** differs by more than 0.001 for 2 genes. Their eigenvalue count differs by 1: the 90 % cutoff falls between two eigenvalues, and float32 (GCTA) and float64 (pipeline) round differently there.
- **ENSG00000184185:** 75 SNPs in GCTA, 74 in the pipeline, with identical p values.
- **Cortex P_mBAT:** 2 genes differ by more than 0.001 (ENSG00000132341, ENSG00000154162; 0.05–0.06 in −log10 p), both with one eigenvalue less in the pipeline (float32 vs float64 at the 90 % cutoff, as above).
- **Conclusion:** with custom SNP sets, including cross-chromosome TOM and Hi-C sets, the pipeline gave the official GCTA result, except for the sets above 20,000 SNPs, which it did not score (fixed 2026-11-14; since then P_fastBAT is exact instead of GCTA's saddlepoint value, see the next sections).

## Python mBAT driver (clean-room replacement of the R code)

**Why (2026-11-13):** `bin/mbat_combo_fork.R` contained `ACATO`, `mbat_SVD` and `allele_flip_gwas_beta` copied verbatim from Share-AL-work/mBAT.combo, which has no licence. `bin/mbat_combo.py` replaces the whole R step. It was written from the mathematics of the paper (Li et al., Am J Hum Genet 2023) and the ACAT formula, not translated from the authors' functions; for our own driver parts (set handling, LD eigen paths, monomorphic drop, gene positions from the annotation) the R driver was the reference. How it works: [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md#step-3--mbat-quadratic-form--acat-combine-mbat_combopy).

**Data:** the five finished MBAT_COMBO tasks of the 2026-11-12 run (PGC2 SCZ daner): Positional 0 kb (`mbat_fce0b4`), 10 kb (`mbat_203924`), 50 kb (`mbat_83dee6`), eQTL+TOM Hippocampus (`mbat_7a9046`), Hi-C+eQTL+TOM Cortex (`mbat_d4e023`). Inputs exactly as in the module: cut panel, `panel.ma`, the task's `.fastbat`, `gene_annotation.tsv`, `--prop 0.9`, 8 workers. Scripts and outputs: `results_manual_test/mbat_validation/python_driver/` (`run_python_driver.sbatch.sh`, job 7270085; `run_r_driver_genome.sbatch.sh`, job 7269954; `compare_python.py`, `floor_exact.py`, `run_compare.sh`, `unit_check.py`). Environment: conda-forge python 3.12, numpy 2, scipy, pandas (`/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/mbat_py_env`).

**Unit checks** (`unit_check.py`, synthetic data, all pass):

- LD eigen paths: dense `eigh` (n ≤ N), SVD `gesdd`, SVD `gesvd` and the Gram-matrix path (n > N) against a direct numpy `z' U_k Λ_k⁻¹ U_k' z` for n = 40–2,500, prop 0.5 / 0.9 / 1: same k, χ² within 4e-15 relative (1.3e-10 for prop = 1, where the smallest eigenvalues enter).
- ACAT against a 400-digit mpmath reference on 2,016 pairs from 1e-320 to 0.999999999: at most 3.7e-16 relative. p = 0 gives 0, p = 1 is taken as 1 − 1e-16 (as GCTA; the old R `ACATO` also returned ≈ 1), NaN is ignored (as before).
- Allele alignment: same orientation kept, swapped flips beta and uses 1 − freq, other alleles (including strand complements) dropped, |Δfreq| > 0.2 dropped, exactly 0.2 kept, missing frequency dropped.
- `.bed` decoding (own numpy reader, no new dependency) on hand-made genotypes with missing codes and N not a multiple of 4; panel A1 frequencies of 200,000 real SNPs equal `plink --freq --keep-allele-order` (A1 = `.bim` column 5, the allele BEDMatrix counted).

**Against the R driver's output** (the task's own `.gene.assoc.mbat`):

| | 0 kb | 10 kb | 50 kb | eQTL+TOM Hippocampus | Hi-C+eQTL+TOM Cortex |
|---|---|---|---|---|---|
| Genes new / R | 44,331 / 44,331 | 54,035 / 54,035 | 54,396 / 54,395 | 45,038 / 45,037 | 44,565 / 44,563 |
| Genes only new (R run lacked them: `dgesdd` did not converge) | 0 | 0 | 1 (ENSG00000253322: 57 eigenvalues, P_mBAT 0.068679 = GCTA) | 1 (ENSG00000212127) | 2 (ENSG00000116030, ENSG00000153989) |
| Chr, Start, End, No.SNPs, SNP_start, SNP_end, TopSNP_Pvalue, No.Eigenvalues, Chisq_fastBAT, P_fastBAT | identical | identical | identical | identical | identical |
| TopSNP identical (genes without a tie) | 44,183 / 44,183 | 53,907 / 53,907 | 54,273 / 54,273 | 44,891 / 44,891 | 44,428 / 44,428 |
| Ties (R wrote `c(...)`); new = first SNP of the R list | 148; 148 | 128; 128 | 122; 122 | 146; 144 | 135; 135 |
| P_mBAT max relative difference | 1.1e-11 | 7.0e-12 | 2.0e-12 | 1.1e-11 | 1.4e-11 |
| P_mBATcombo ≤ 1e-12 relative | 43,413 | 52,585 | 52,686 | 43,821 | 42,812 |
| P_mBATcombo: ACAT precision fix (absolute change ≤ 1e-15) | 916 | 1,438 | 1,709 | 1,214 | 1,748 |
| of these > 1 % (all with R P_mBATcombo < 1e-14) | 25 | 51 | 54 | 40 | 35 |
| P_mBATcombo: other (rounding of P_mBAT, ≤ 1.3e-11 relative) | 2 | 12 | 0 | 2 | 3 |
| Genes with R P_mBATcombo < 1e-14; new vs exact ACAT (max relative) / R vs exact (max) | 167; 5.4e-15 / 0.39 | 375; 4.8e-15 / 0.66 | 453; 6.7e-15 / 0.40 | 246; 5.2e-15 / 0.39 | 387; 6.8e-15 / 0.58 |

- The 4 extra genes are the SVD fallback of the earlier table, now present. The Python driver's `gesdd` failed on other sets (572, 718 and 1,016 SNPs; LAPACK convergence depends on the exact input, and Python decomposes the transposed matrix); `gesvd` then succeeded, so the Gram path was not needed. A same-setup rerun of the current R driver (with its Gram fallback) gives the same values for all 4 genes (≤ 5e-14 relative).
- "Exact ACAT" is a 400-digit mpmath ACAT of the gene's own P_fastBAT and P_mBAT (`floor_exact.py`).
- The 2 tie cases of Hippocampus that differ (ENSG00000160714, ENSG00000136827) are cross-chromosome ties (6:27357456 vs 5:140117437): R listed them by base-pair position ignoring the chromosome, the new driver takes panel order (chromosome, then position).
- SNP_start / SNP_end keep the R definition: the set's SNP with the smallest / largest base-pair position, regardless of chromosome (identical for all genes).
- The outputs with 1 and 8 workers are byte-identical (1,880-gene samples of all three tasks).

**Against GCTA 1.95.4 `--mBAT-set-list`** (official implementation, same sets; job 7269866):

| Task | Genes in both | same No.SNPs / No.Eigenvalues | median / max \|Δ −log10 p\| P_mBAT | median / max \|Δ −log10 p\| P_mBATcombo |
|---|---|---|---|---|
| Positional 0 kb | 44,331 | 44,330 / 44,330 | 4.8e-7 / 0.003 | 3.6e-7 / 0.14 |
| eQTL+TOM Hippocampus | 45,038 | 45,037 / 45,036 | 5.2e-7 / 0.021 | 3.8e-7 / 0.14 |
| Hi-C+eQTL+TOM Cortex | 44,565 | 44,564 / 44,562 | 5.5e-7 / 0.064 | 4.1e-7 / 0.16 |

- The largest P_mBATcombo differences are the genes below 1e-14, where **GCTA itself is imprecise**: recomputed exactly from GCTA's own component p values, GCTA's P_mBATcombo is off by up to 39 % for Positional / Hippocampus (25 / 38 genes above 1 %) and 43 % for Cortex (32 genes). GCTA's `mbat_ACATO` uses 1/(pπ) only below p = 1e-16 and `tan((0.5 − p)π)` above, which loses precision for p between 1e-16 and ~1e-14, and the old R `ACATO` had the same error. So "closer to GCTA" is not the criterion there; the new values are the exact ACAT.
- Cortex (job 7269866_2 finished 2026-11-14, 11 h 49 min): of the 387 genes below 1e-14, the new value is within 6.8e-15 of the exact ACAT (0 genes above 1 %), the R value up to 58 % off (35 genes), GCTA's own up to 43 % (32 genes). The 141 genes only GCTA scores are the 124 non-annotation genes and the 17 sets above 20,000 SNPs (see the set-list section above).

**Against GCTA's native `--mBAT-combo`** (windows 0 / 10 / 50 kb, `gcta_native/`, `compare_native.py`, outputs in `python_driver/native/`): the same picture as for the R driver. Spearman 1.0 for all three p values; identical significant genes (P_mBATcombo < 2.5e-6: 634 / 1,073 / 1,283, GCTA = pipeline = both); No.Eigenvalues identical except 1 / 1 / 2 genes; at 50 kb ENSG00000253322 is now in both (54,339 genes). TopSNP agrees for more genes than before (38,012 instead of 37,900 at 0 kb) because ties now give one SNP.

**Run time and memory** (exbio-cpu, 8 CPUs, `--hint=nomultithread`; R = the current R driver rerun with the same inputs and setup, job 7269954; MaxRSS from `sacct`, which sums all forked workers):

| Task | R: wall / sacct MaxRSS | Python: wall / sacct MaxRSS | R step in the 2026-11-12 pipeline run |
|---|---|---|---|
| Positional 0 kb | 5 min 47 s / 14.7 GB | 2 min 13 s / 3.7 GB | 8.5 min |
| Positional 10 kb | 10 min 24 s / 21.1 GB | 2 min 12 s / 5.4 GB | 11.5 min |
| Positional 50 kb | 14 min 10 s / 32.5 GB | 5 min 25 s / 12.1 GB | 22 min |
| eQTL+TOM Hippocampus | 8 min 34 s / 20.7 GB | 2 min 16 s / 4.1 GB | 10 min |
| Hi-C+eQTL+TOM Cortex | 8 min 36 s / 22.2 GB | 3 min 5 s / 6.1 GB | 12.4 min |

| 1,880-gene sample (`sample.annot`) | R 8 workers | Python 8 workers | R 1 worker | Python 1 worker | sacct MaxRSS R / Python, 8 workers |
|---|---|---|---|---|---|
| Positional | 49 s | 34 s | 2 min 51 s | 1 min 39 s | 7.7 / 1.9 GB |
| eQTL+TOM Hippocampus | 49 s | 37 s | 2 min 59 s | 1 min 21 s | 7.4 / 2.0 GB |
| Hi-C+eQTL+TOM Cortex | 55 s | 56 s | 3 min 14 s | 1 min 37 s | 8.0 / 2.4 GB |

- The Python driver is 2.6–4.7× faster genome-wide and needs 2.7–5× less memory (sacct). Start-up (reading `.bim` and `.ma`, one pass over the `.bed` for frequencies and monomorphic SNPs, mapping the sets) takes about 30 s on the samples and 33–77 s genome-wide; it dominates the 8-worker sample runs.
- `/usr/bin/time` peak RSS (largest single process) of the Python runs: 2.0–6.1 GB genome-wide, 1.5–1.6 GB on the samples.
- The node load differed between jobs (several jobs per node), so the times are ±20 %.

**Conclusion:** the Python driver reproduces the R driver gene by gene. The only differences are the two deliberate changes (exact ACAT, one TopSNP on ties) and the 4 genes the R run had no result for. It is now the pipeline's mBAT step (`modules/local/mbat_combo/main.nf`); R is no longer needed in the module environment.

## fastBAT in Python (clean-room replacement of GCTA `--fastBAT`)

**Why (2026-11-14):** GCTA is GPLv3 source; the pipeline is MIT and should not depend on it. GCTA 1.94.1 `--fastBAT` also silently ignored sets with more than 20,000 SNPs (17 Hi-C+eQTL+TOM Cortex genes had no mBAT-combo, fastBAT or mBAT result), needed chunking because of its memory use, and aborted on sets without usable SNPs. fastBAT is now computed in `bin/mbat_combo.py` from the same LD as mBAT. It is written from the fastBAT paper (Bakshi et al., Sci Rep 2016) and black-box tests of the GCTA binaries; GCTA's fastBAT code was not read. How it works: [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md#step-2--fastbat-mbat-and-acat-mbat_combo-mbat_combopy).

**Data:** the five MBAT_COMBO tasks of the 2026-11-12 run (PGC2 SCZ daner; Positional 0 kb `mbat_fce0b4`, 10 kb `mbat_203924`, 50 kb `mbat_83dee6`, eQTL+TOM Hippocampus `mbat_7a9046`, Hi-C+eQTL+TOM Cortex `mbat_d4e023`), 1000G EUR (503 samples). References: the pipeline's GCTA 1.94.1 values (`<task>.fastbat` of 2026-11-12, as in the Python-driver output of 2026-11-13) and GCTA 1.95.4 `--mBAT-set-list` (job 7269866). Scripts and outputs: `results_manual_test/mbat_validation/fastbat_python/` (`blackbox/`, `pvalue/`, `pmethod/`, `pruning/`, `cortex52/`, `freqfill/`, `genome/`, `chain/`, `compare_genome.py`). Environment: `mbat_py_env` (python 3.12, numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, mpmath 1.4.1).

### Black-box behaviour of GCTA fastBAT

From synthetic panels (GCTA 1.94.1 and 1.95.4 give identical results on all of them):

| Question | GCTA | Pipeline |
|---|---|---|
| Statistic | Σ (b/se)² over the kept SNPs (the p column of the `.ma` is ignored) | same |
| LD cutoff | r² > 0.9 ("maximum LD cutoff 0.948683" = √0.9) | same (`--fastbat-r2 0.9`) |
| Which SNP of a high-LD pair is dropped | rank by the number of high-LD partners in the set (fewest first, ties in set order), drop the later of each pair; fits all 116 test sets (pairs, chains, paths, stars, all orders) | same |
| Depends on the other sets of the run | no (a set alone = the same set inside its 300-set chunk) | no (per set) |
| No.SNPs of `.fastbat` | after pruning | not written (No.SNPs stays the mBAT count) |
| Single-SNP set | exact χ²₁ tail | same |
| p value, 2+ SNPs | Barndorff-Nielsen saddlepoint approximation (matches to 6 digits; on 242 real Cortex genes with our pruned eigenvalues: median relative difference 2.8e-6, max 5e-3) | exact (see below) |
| Monomorphic SNP | kept: its χ² counts, eigenvalue 0 | dropped (as mBAT); 1 such SNP among the PGC2 SNPs of the panel |
| Missing genotypes | kept (LD with mean imputation) | dropped (as mBAT); 0 in the EUR panel |
| \|b/se\| ≳ 30 | wrong Chisq (z = 30 → 1176 instead of 900; z ≥ 38 → −9) | (b/se)² |

### p value of Σ λⱼ χ²₁: method choice

**Test bank** (`pvalue/bank.py`, job 7275317): 48 spectra × target p 0.9 … 1e-300. References: closed forms (equal eigenvalues: χ²ₙ tail; every eigenvalue twice: hypoexponential sum at 600 digits) and, for real spectra, the Bromwich integral in mpmath at 50 digits; the independent branch-cut formula (real-axis integrals between the 1/(2λⱼ), 60 digits) agrees with it to ≤ 7.5e-10 (its own quadrature error). Spectra: 1–1,000 equal eigenvalues; 2–100 distinct pairs; 2 near-degenerate cases; 33 real pruned-LD spectra of Cortex sets (2–503 eigenvalues); 3,000 synthetic eigenvalues.

| Max relative error | p 1e-4 – 1 | 1e-15 – 1e-4 | 1e-100 – 1e-15 | 1e-300 – 1e-100 |
|---|---|---|---|---|
| **`wchisq_sf` (chosen): exact inversion, saddle-point parabola** | 2.5e-12 | 7.4e-15 | 8.7e-14 | 3.0e-13 |
| Barndorff-Nielsen saddlepoint (= GCTA) | 5.9 % | 10 % | 15 % | 16 % (0.064 in −log10 p) |
| Lugannani-Rice saddlepoint | 6.7 % | 7.1 % | 12 % | 15 % |
| Imhof (1961), `scipy.integrate.quad` | 0.34 % | fails (up to 10⁴×) | fails | fails |
| Liu, Tang & Zhang (2009) | 14 % | 96 % | 100 % | 100 % |

- **Chosen:** the exact inversion on a parabola through the saddle point (`wchisq_sf`). Its relative error stays ≤ 3e-13 (2.5e-12 for the 3,000-eigenvalue spectrum near p = 0.5) over the whole range, also for 3,000 eigenvalues and at 1e-300; median 0.9 ms per call.
- **Saddlepoint approximations** (Barndorff-Nielsen = what GCTA uses, Lugannani-Rice; Kuonen 1999): 1–16 % relative error, worst for few eigenvalues and small p.
- **Imhof (1961)** with adaptive quadrature: accurate only for p ≳ 1e-4 (absolute error ~1e-15), unusable below.
- **Liu et al. (2009)** moment matching: up to 14 % error even for p > 1e-4, orders of magnitude off in the tail.
- Davies' (1980) algorithm was not implemented: like Imhof it controls the absolute error, so it cannot reach relative accuracy at 1e-300.
- 2026-11-14 fix during the validation: the first version used a parabola curvature that was too strong for spectra with many similar eigenvalues (relative error up to 3.8e-3 for 100 equal and wrong for 1,000 equal eigenvalues; real spectra ≤ 1.5e-13). The curvature is now capped (`alpha = gamma / (sig * max(1, x * sig))`), and the bank above is the rerun. Genome-wide effect of the fix: ≤ 1e-8 relative in P_fastBAT on the five tasks; the tables below use the final code.

### Genome-wide against GCTA

New = `mbat_combo.py` (final code, full 1000G EUR panel, `chain/`); old = the pipeline's 2026-11-12 values (GCTA 1.94.1 chunked fastBAT, Python mBAT). |Δ| = |Δ −log10 p|.

| | 0 kb | 10 kb | 50 kb | eQTL+TOM Hippocampus | Hi-C+eQTL+TOM Cortex |
|---|---|---|---|---|---|
| Genes new / old | 44,331 / 44,331 | 54,035 / 54,035 | 54,396 / 54,396 | 45,038 / 45,038 | 44,582 / 44,565 (+17) |
| No.SNPs, No.Eigenvalues, P_mBAT (genes in both) | identical | identical | identical | identical | identical |
| Chisq_fastBAT differs (> 1e-5 relative) | 45 | 78 | 201 | 46 | 56 |
| P_fastBAT: Spearman | 0.99997 | 0.99998 | 0.99998 | 0.99996 | 0.99997 |
| P_fastBAT: \|Δ\| median / max | 0.0040 / 0.39 | 0.0074 / 0.32 | 0.0075 / 0.16 | 0.0042 / 0.39 | 0.0047 / 0.45 |
| … genes with the same Chisq: median / max | 0.0040 / 0.064 | 0.0073 / 0.064 | 0.0075 / 0.061 | 0.0042 / 0.066 | 0.0047 / 0.067 |
| P_fastBAT: genes \|Δ\| > 0.001 / > 0.01 | 31,597 / 11,931 | 47,678 / 21,247 | 48,640 / 21,705 | 32,836 / 12,526 | 32,917 / 13,413 |
| P_fastBAT < 2.5e-6: new / old / both | 642 / 638 / 638 | 1,071 / 1,061 / 1,060 | 1,297 / 1,292 / 1,292 | 770 / 763 / 763 | 1,194 / 1,192 / 1,191 |
| P_mBATcombo: \|Δ\| median / max | 0.0018 / 0.15 | 0.0033 / 0.28 | 0.0035 / 0.13 | 0.0018 / 0.066 | 0.0019 / 0.45 |
| P_mBATcombo: genes \|Δ\| > 0.001 / > 0.01 | 26,920 / 5,131 | 41,818 / 9,609 | 41,811 / 11,971 | 27,772 / 5,101 | 27,595 / 5,901 |
| P_mBATcombo < 2.5e-6: new / old / both | 658 / 658 / 658 | 1,077 / 1,074 / 1,074 | 1,286 / 1,284 / 1,283 | 915 / 914 / 914 | 1,344 / 1,343 / 1,341 |
| **vs GCTA 1.95.4:** Chisq_fastBAT differs | 44 | – | – | 45 | 100 |
| vs GCTA 1.95.4: P_fastBAT \|Δ\| median / max | 0.0040 / 0.39 | – | – | 0.0042 / 0.39 | 0.0047 / 0.45 |
| vs GCTA 1.95.4: P_mBATcombo < 2.5e-6 new / GCTA / both | 658 / 658 / 658 | – | – | 915 / 914 / 914 | 1,361 / 1,360 / 1,358 |

- **Genes:** identical sets of genes, No.SNPs and No.Eigenvalues for all tasks, plus the **17 Cortex sets with 20,401–28,611 SNPs** that GCTA 1.94.1 ignored. Against GCTA 1.95.4 (which scores them) these 17 genes have identical No.SNPs, P_mBAT within 1.5e-4 and P_fastBAT within 0.039 in −log10 p (median 0.011, the p-value method); all 17 are significant (P < 2.5e-6) for fastBAT and mBAT-combo in both.
- **P_mBAT and No.Eigenvalues:** unchanged (P_mBAT max relative difference 0). **P_mBATcombo** changes only through P_fastBAT: it equals ACAT(new P_fastBAT, old P_mBAT) exactly for every gene.
- **Chisq_fastBAT** (the pruning) is identical for 99.6–99.9 % of the genes. The rest:
  - Positional (vs the 2026-11-12 GCTA run): 45 genes differ; 44 of them have an LD pair within 1e-5 of the cutoff r² = 0.9 (26 within 1e-7), where GCTA's float32 LD and our float64 LD round to different sides.
  - Cortex (vs the GCTA rerun of 2026-11-14, see below): 100 genes differ, **all 100** with a pair within 1e-5 of the cutoff (77 within 1e-7).
  - The one exception, ENSG00000101082 (nearest pair 0.021 from the cutoff), is a GCTA run artefact (next point).
- **The 52 Cortex genes with P_fastBAT 1.94.1 ≠ 1.95.4** (found 2026-11-14, see the set-list section): not a version difference. A rerun of the old fastBAT step on 2026-11-14 (same chunks, same `fastbat_run.py` commands, same conda GCTA 1.94.1 binary, `cortex52/rerun_cortex_fastbat.sbatch.sh`) reproduces GCTA 1.95.4 for all genes (max 1.3e-5 in −log10 p) and differs from its own 2026-11-12 output for 72 genes. 71 of these 72 have an LD pair within 1e-5 of the cutoff (60 within 1e-7): GCTA's float32 pruning flips such pairs between runs (2026-11-12 on an Intel Xeon node, the rerun on an AMD EPYC node). The 52 are the 72 with a P difference > 0.001. The exception is ENSG00000101082 (nearest pair 0.021 from the cutoff): 36 SNPs after pruning on 2026-11-12, 37 in every rerun (alone, in its full chunk, through `fastbat_run.py`, with the release and the conda 1.94.1 binary and with 1.95.4); the cause could not be found (`fastbat_run.py` is not under version control, so its 2026-11-12 state is unknown). Python fastBAT: new Chisq 52.4294 = rerun and 1.95.4, P 0.1070 (GCTA rerun 0.1044, the p-value method; 2026-11-12: Chisq 52.4283, P 0.0900).
- **P_fastBAT where the pruning agrees** (same Chisq): the new p is exact, GCTA's is the saddlepoint value. |Δ| median 0.004–0.0075, max 0.067. The new p is larger for most genes with p > 1e-4 and smaller below 1e-8 (by 0.04–0.067 for p < 1e-15): the saddlepoint error.
- **Largest P_fastBAT differences** (0.16–0.45): genes whose pruning differs (a borderline pair drops a SNP with a large χ²), plus the p-value method.
- **Significant genes** (P < 2.5e-6, gene intersection): for P_fastBAT 3–11 genes per task become significant and 0–1 drop out (the exact p is smaller than the saddlepoint value in the far tail); for P_mBATcombo 0–3 become significant and 0–2 drop out, all close to the threshold.

### Frequency fill moved from GCTA into `mbat_combo.py`

`freqfill/` (Cortex task, genome-wide): in the task's `panel.ma` the frequency was set to NA for a random 30 % of the SNPs (1,515,127 of 5,052,489). Old route: `gcta64 --freq` on these SNPs + the former `prepare_ma.py fill-freq` (code from git HEAD). New route: the NA `.ma` straight into `mbat_combo.py`. Both give a **byte-identical** `.gene.assoc.mbat` (44,582 genes; 1,515,127 frequencies filled, no SNP dropped). PGC2 itself has a frequency for every SNP (`freq_missing.snps` was empty in all five tasks), so the move changes nothing there.

The `.ma` written by the new PREPARE_MA (`prepare_ma.py` without the subcommand, run by hand with the module's `ext.args`) is byte-identical to the 2026-11-12 task's `mbat_fce0b4.ma`.

### Run time and memory

Hand-run of the module command lines (`chain/run_prepare.sbatch.sh`, job 7275303; `chain/run_mbat.sbatch.sh`, job 7275304; exbio-cpu, Intel Xeon Gold 6148, 8 CPUs, `--hint=nomultithread`; sacct MaxRSS, which counts every forked worker; old = MBAT_COMBO tasks of 2026-11-12, Nextflow trace):

| Task | New MBAT_COMBO (full panel): wall / MaxRSS | Old MBAT_COMBO task: wall / peak RSS |
|---|---|---|
| Positional 0 kb | 3 min 04 s / 4.7 GB | 25 min 17 s / 23.3 GB |
| Positional 10 kb | 3 min 38 s / 5.9 GB | 39 min 26 s / 32.2 GB |
| Positional 50 kb | 6 min 51 s / 12.7 GB | 56 min 25 s / 46.7 GB |
| eQTL+TOM Hippocampus | 3 min 24 s / 5.0 GB | 29 min 57 s / 27.8 GB |
| Hi-C+eQTL+TOM Cortex | 7 min 12 s / 7.1 GB | 36 min 49 s / 31.5 GB |
| PREPARE_MA (once for all five) | 12 min 23 s / 10.8 GB | (inside every old task) |
| MBAT_TO_GENESOUT (per tool) | ~2 s / 0.2 GB | (inside the old task) |

- Task time for the five mappings: 36 min instead of 188 min; MBAT_COMBO alone 5–11× faster with 3.7–5.6× less memory.
- Full panel against the old PLINK cut (50 kb / Cortex): byte-identical output; `plink --extract` 37 / 47 s and 17.8 GB, then 5 min 38 s / 5 min 39 s on the cut panel, against 6 min 45 s / 7 min 07 s on the full panel. The PLINK process was not kept (internals doc).

### Conclusion

The Python fastBAT reproduces GCTA's SNP filtering, statistic and pruning, except at LD pairs within float rounding of the cutoff (0.1–0.4 % of genes). Its p value is exact where GCTA's is a saddlepoint approximation (median 0.004–0.0075, at most 0.067 in −log10 p for the same SNPs). It has no set-size limit (17 Cortex genes gained, matching GCTA 1.95.4), needs no GCTA or PLINK, and the chain takes 36 instead of 188 min of task time for the five PGC2 mappings. The module wiring itself (PREPARE_MA → MBAT_COMBO → MBAT_TO_GENESOUT) is untested until the next `-resume`, which reruns every MBAT_COMBO task.


## First pipeline run of the Python chain (2026-11-14)

**Run:** `samplesheet_nmagma_paper_only.csv` (17 PGC1_Sweden+PGC2 meta rows, 4 T2D Mahajan 2018b rows), `-resume 09864fd7`, finished OK; 38 MBAT_COMBO, 38 MBAT_TO_GENESOUT, 3 PREPARE_MA tasks, no failures. So the wiring PREPARE_MA → MBAT_COMBO → MBAT_TO_GENESOUT works in Nextflow. Scripts and results: `results_manual_test/mbat_validation/pipeline_run_2026-11-14/` (`match.py`, `cmp.py`, `sameset.py`, `three_way.py`).

**Against the old R/GCTA tasks with the same `.annot` and GWAS** (work dirs of 2026-11-11 / 2026-11-12, paired by annot name and GWAS file):

- **SCZ (34 tasks, PGC1_Sweden and PGC2 daner):** on genes whose SNP set is unchanged, P_mBAT is identical (max 5e-12 relative). P_fastBAT moves as expected from the exact p value (median 0.003–0.007 in −log10 p).
- **SCZ Hi-C mappings:** 8,400–11,500 genes per mapping have a different SNP set, because the Hi-C mapping now uses the BIM's own SNP ids (uncommitted `bin/hic_utils.py` change, see [mapping_strategies.md](mapping_strategies.md)). That is a mapping change, not an mBAT difference.
- **T2D (4 tasks): P_mBAT differs for 1,000–1,200 genes per task** (up to 1.3 in −log10 p) with identical inputs, No.SNPs and No.Eigenvalues.

**Cause (T2D): a degenerate eigenvalue at the 90 % cutoff.** T2D contains very rare SNPs; in the 503-sample panel many are singletons. Each such SNP is nearly uncorrelated with all others and adds an eigenvalue of 1 + 1/502 = 1.001992, so the LD matrix has a large group of equal eigenvalues, and the 90 % cutoff falls inside that group (checked for ENSG00000011021, ENSG00000269468, ENSG00000169914: λ_k = λ_k+1 = … = 1.001992). Within a group of equal eigenvalues the eigenvectors are only defined up to a rotation, so keeping part of the group makes the mBAT χ² depend on the LAPACK routine. GCTA 1.95.4 (float32), the old R driver and the Python driver therefore give three different values; it is a property of the truncation, not a bug of one implementation.

- R vs Python with `--prop 1` (no truncation): identical for all subsets tested; with `--prop 0.9` they diverge only once the set reaches the degenerate group.
- GCTA 1.95.4 `--mBAT-set-list` on T2D positional (job 7276357, 1 h 36 min, 22 GB), 47,371 genes with the same No.SNPs and k: P_mBAT differs by > 1e-3 in −log10 p for 1,094 genes (Python) and 1,119 genes (R); where Python and R differ, Python is closer to GCTA for 645 genes and R for 470. Significant genes (P_mBATcombo < 2.5e-6) are the same 775 in GCTA, R and Python (Python has 4 more, from the exact P_fastBAT).
- PGC2 / PGC1_Sweden are not affected (no such singletons in the sets).

**P_fastBAT T2D positional against GCTA 1.95.4:** as expected from the exact p value, except ENSG00000148737 (TCF7L2, 1,132 SNPs): Chisq 26,253 (Python) vs 22,434 (GCTA 1.94.1 and 1.95.4), i.e. the pruning keeps different SNPs; P is 5e-312 vs 2e-265, so the gene is extremely significant either way. Two further genes (ENSG00000004399, ENSG00000133392) differ in Chisq by < 2 %. Not yet explained; possibly the tie rule of the pruning order for groups of identical SNPs.

**Fix (2026-11-14, decided by the user): tied eigenvalues are kept together.** `mbat_combo.py` extends k over all eigenvalues tied with λ_k (difference ≤ 1e-9 × λ_1, `--eigen-tie-tol`, passed in `ext.args` so the change is part of the task hash). The alternative (dropping panel singletons before the LD step) was not chosen.

- Unit test (`results_manual_test/mbat_validation/eigen_ties_2026-11-14/unit_ties.py`): a spectrum with 30 tied eigenvalues across the cut, eigenvectors rotated randomly inside the group 20 times: the plain cut gave χ² from 37.2 to 93.7, the new rule 121.886 every time (k 31 → 45, the end of the group).
- Genome-wide on the inputs of four MBAT_COMBO tasks of the 2026-11-14 run (job 7276695, 4–7 min each, 5.4–6.9 GB):

| Task | Genes with changed k | k change (median / max) | P_mBAT changed > 1e-3 in −log10 p (max) | P_mBATcombo < 2.5e-6 new / before / both |
|---|---|---|---|---|
| PGC2 positional (`mbat_4df158`) | 0 | – | 0 | 658 / 658 / 658 |
| PGC2 Hi-C+eQTL+TOM Cortex (`mbat_17ed1d`) | 0 | – | 0 | 1,406 / 1,406 / 1,406 |
| T2D positional (`mbat_2b866b`) | 1,198 | +2 / +15 | 1,156 (0.82) | 779 / 779 / 779 |
| T2D eQTL+Hi-C (`mbat_43f08b`) | 1,029 | +2 / +15 | 992 (0.82) | 829 / 829 / 829 |

- Everything else is unchanged: SCZ outputs identical; P_fastBAT identical up to 1e-12 rounding.
- Against GCTA 1.95.4 (T2D positional) the changed genes now differ by design: GCTA keeps the plain k for all 1,198 of them (P_mBAT > 1e-3 apart: 1,177 genes instead of 1,095). GCTA's value for these genes depends on its eigensolver, so it is not a reference there.

## mBAT speedup

Checked on 2026-11-10 with task `mbat_555978` (SCZ daner).

- **Sample:** 257 genes, 14 of them through the SVD path.
- **Agreement:** the new driver with 8 workers agrees exactly with the original serial driver in genes, SNP counts, top SNPs and number of eigenvalues. P_mBAT and P_mBATcombo differ by less than 4e-14 relative.
- **Speed:** on this sample 1 min 56 s instead of 54 min 50 s. A whole task (44,985 genes) takes about 7 min with a peak of 19 GB. With the original driver, a task was estimated at one to several days.

## Agreement between methods

Run `results_mbat_combo`, 2026-11-12:

- **Data:** 77 analyses (SCZ: PGC1_Sweden, PGC2 and their meta-analysis; T2D Mahajan 2018b) with positional, eQTL, Hi-C and TOM mappings.
- **Measure:** Spearman ρ of −log10 p on the gene intersection.

| Pair | Median | Range |
|---|---|---|
| MAGMA ↔ PascalX | 0.91 | 0.82–0.95 |
| MAGMA ↔ mBAT | 0.91 | 0.78–0.92 |
| PascalX ↔ mBAT | 0.79 | 0.65–0.83 |

- A method that is broken, for example by an allele-alignment error, would give ρ ≈ 0. The lowest values (T2D, 10/50 kb windows) are lower for all three methods at once.
- λ_GC (MAGMA 1.6–4.0) rises with sample size, which is plausible for polygenic traits.
- **Conclusion:** the results are plausible and consistent with each other. This does **not** prove that they are identical to the original code.

## nMAGMA reproduction

Comparison with the nMAGMA paper (as of 2026-10-05): numbers of significant genes for SCZ, MAGMA, protein-coding genes only and Bonferroni correction:

- **Mappings with Hi-C:** 91–100 % of the paper's numbers.
- **Positional and positional + eQTL:** about 78 % (595 instead of 761).
- **Probable cause:** our PGC2 file contains all 52 sub-studies, while the paper used only the 49 European ones. The 49-EUR file is not publicly available.
- **Ruled out:** the gene definitions and the eQTL filter.

## Still open

1. ✅ **Full mBAT comparison** (job 7267463, 2026-11-12 – 2026-11-13, done): the original `git show HEAD:bin/mbat_combo_fork.R` against the new driver on 3 tasks.
   - **Positional** (done 2026-11-13): 1,880/1,880 identical (No.SNPs, TopSNP, No.Eigenvalues, P_fastBAT); P_mBAT / P_mBATcombo < 5e-13 relative. The original took 6 h 48 min for them (R step alone), peak 20 GB.
   - **eQTL+TOM Hippocampus** (done 2026-11-13): 1,880/1,880 identical, 280 via SVD; P < 1.1e-12 relative; 8 h 28 min with the original (R step alone), peak 22 GB. Of these, 155 genes are cross-chromosome: their statistics are identical too, but the original writes them **without Start/End and partly with a wrong chromosome** (e.g. ENSG00000101266, a chr20 gene, as chr 10; its first SNP is on chr 5). That is exactly the bug the new driver fixes (table above); the statistics themselves were never wrong.
   - **Hi-C+eQTL+TOM Cortex** (done 2026-11-13): 1,880/1,880 identical, 280 via SVD, 130 cross-chromosome; P_mBAT < 6.2e-13, P_mBATcombo < 1.2e-11 relative; 9 h 54 min with the original (R step alone), peak 30 GB.
   - **Conclusion:** the new driver reproduces the original exactly on all three mapping types; the only differences are the deliberate fixes in the table above.
   - **Run time on the same 1,880 genes** (R step only, same node type exbio-cpu, 2026-11-13; new driver: `run_new_timing.sbatch.sh`, job 7269496, inputs as in the module, i.e. the cut panel):

     | Task | Original (serial, full panel) | New, 1 worker | New, 8 workers (as in the pipeline) | Speedup serial / 8 workers | Peak memory original / new |
     |---|---|---|---|---|---|
     | Positional | 6 h 48 min | 2 min 51 s | 49 s | 143× / 504× | 20 GB / 1.5 GB |
     | eQTL+TOM Hippocampus | 8 h 28 min | 2 min 59 s | 49 s | 170× / 620× | 22 GB / 1.4 GB |
     | Hi-C+eQTL+TOM Cortex | 9 h 54 min | 3 min 14 s | 55 s | 184× / 650× | 30 GB / 1.5 GB |

     - The output with 1 and with 8 workers is byte-identical.
     - The sample is deliberately enriched with large sets (280 of 1,880 above 503 SNPs, the 5 largest up to ~19,900 SNPs), so these times are not a fraction of a whole task. A whole MBAT_COMBO task of the 2026-11-12 run (fastBAT + R step, 8 CPUs) took 25 / 30 / 37 min for these three tasks.
     - The speedup is large even for positional mapping: the original loses most of its time per gene (serial, per-gene SNP matching against ~10M GWAS / 25M panel SNPs, reading the full 3 GB `.bed` over NFS) and in `eigen()` on long genes (up to ~18,000 SNPs even at 0 kb). The authors' `mbat_SVD()` does not compute any decomposition itself; it receives it. The SVD in `ld_eigen()` is our addition.
     - Memory of the new driver is the largest single process measured by `/usr/bin/time`; with 8 forked workers the sum is higher (whole task: 19 GB, see [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md)).
   - **Sample:** 1,880 genes per task, stratified by set size, including the 5 largest sets (up to 19,877 SNPs) and 280 sets with more than 503 SNPs (SVD path). Script: `results_manual_test/mbat_validation/run_validation.sbatch.sh` (`prep.py`, `compare.py`).
   - Genes with monomorphic SNPs would have been excluded, because the original crashes on them. There were 0 in all three tasks.
2. **mBAT follow-ups** (assessment of 2026-11-13). The implementation is validated; these are refinements:
   - ✅ **Degenerate eigenvalues at the 90 % cutoff** (found and fixed 2026-11-14: tied eigenvalues kept together, see "First pipeline run of the Python chain").
   - **fastBAT pruning for TCF7L2** (T2D positional): Chisq 26,253 vs GCTA 22,434; cause open.
   - **Rerun MBAT_COMBO** so that the 16 genes of the SVD fallback get a result in the existing results: done for the tasks of the 2026-11-14 run; all others follow with the next run, which recomputes every task (new ids of 2026-11-16).
   - ✅ **ACAT precision** (done 2026-11-13, Python driver: exact ACAT, see above). Original note: use GCTA's special case for p < 1e-16 (`mbat_ACATO`), or compute with `pcauchy(lower.tail = FALSE)`. The R `ACATO()` has a floor of ~6.7e-16, so the most significant genes tie there. This changes results only for genes with P_mBATcombo < 1e-14.
   - ✅ **TopSNP ties** (done 2026-11-13, Python driver: first SNP in panel order). Original note: the authors' function writes `c("a","b")` when two SNPs have exactly the same p. Writing only the first would be cleaner. It is a text column only.
   - **Cross-chromosome LD** (TOM and trans-eQTL/Hi-C sets): it is estimated from 503 people, so each correlation carries noise of about ±0.045, while the true value is ~0. A method question to test: set LD between chromosomes to 0, which makes R block-diagonal per chromosome. This would change results.
   - ✅ **Sets with more than 20,000 SNPs** (found 2026-11-14, Hi-C+eQTL+TOM Cortex: 17 annotated genes; done 2026-11-14): fastBAT is computed in `mbat_combo.py` from the same LD, without a size limit, validated against GCTA ([fastBAT in Python](#fastbat-in-python-clean-room-replacement-of-gcta---fastbat)). The 17 genes are in every result computed since 2026-11-14; the next run (new ids) recomputes all older ones.
   - ✅ **Run the new module chain** (PREPARE_MA → MBAT_COMBO → MBAT_TO_GENESOUT): done in the pipeline run of 2026-11-14 (38 MBAT_COMBO, 38 MBAT_TO_GENESOUT, 3 PREPARE_MA tasks, no failure; [First pipeline run of the Python chain](#first-pipeline-run-of-the-python-chain-2026-11-14)).
   - **Second data set against GCTA native:** so far only PGC2 (daner format) has been compared. T2D positional (a different GWAS format, so a different `.ma` build) would take about 30 min.
3. **Size of the deliberate changes:** count, per task, how many genes each change in the table above affects.
4. **Biological check:**
   - SZDB hits (`assets/szdb_prioritized_genes*.tsv`) on the gene intersection;
   - overlap with the top genes in `results_nmagma_paper_only`.
