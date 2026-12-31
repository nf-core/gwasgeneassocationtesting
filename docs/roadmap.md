# Open work

Planned work that is not done yet, with the decisions and facts already settled. The open validation steps are in [validation.md](additional/validation.md#still-open).

## Containers for PascalX and mBAT-combo (Apptainer)

**Goal:** make PascalX and mBAT-combo reproducible with Apptainer images, so a run can use `-profile apptainer,slurm` instead of `conda,slurm`.

**Status (2026-11-12):** not started. The `containers/` directory does not exist yet.

- PascalX no longer needs a hand-built environment. PASCALX_COMPILE builds it from `assets/pascalx-79ecec6.tar.gz` and applies the rsID patch.
- The mBAT-combo chain (MBAT_COMBO_GWAS_CONVERTER, MBAT_COMBO, MBAT_COMBO_OUTPUT_CONVERTER) runs in its module conda environments (pinned python 3.12.16, numpy 2.5.4, scipy 1.18.1, pandas 3.1.1). Since 2026-11-14 it needs no GCTA and no PLINK, so a plain Python image (or a BioContainers multi-package `numpy`/`scipy`/`pandas` container) is enough; the modules have no `container` directive yet.

### Already decided

- **Build:** Apptainer `.def` → local `.sif`, with no registry. Build with `apptainer build --fakeroot`. The fallback is `docker build` followed by `apptainer build x.sif docker-daemon://x`.
- **What goes into the image:** only third-party libraries (PascalX v0.0.5 / commit 79ecec6 with the rsID patch, PLINK for the PascalX panel build, pandas, numpy and scipy). mBAT-combo no longer needs R (since 2026-11-13) or GCTA and PLINK (since 2026-11-14, fastBAT in `bin/mbat_combo.py`).
- **What stays out of the image:** the pipeline code (`bin/`, modules, configs). Nextflow puts `bin/` on the `PATH` inside the container at run time, so editing a script needs no rebuild.
- **MAGMA** stays a host binary (`container = null`).
- **Wiring:** `withName: 'PASCALX|PASCALX_REFPANEL_CONVERTER'` and `withName: 'MBAT_COMBO_GWAS_CONVERTER|MBAT_COMBO|MBAT_COMBO_OUTPUT_CONVERTER'` with `container = '<sif_dir>/…'` in `custom_nextflow.config`, plus `apptainer.autoMounts = true` and, if needed, `-B /nfs/data/DyHealthNet`.

### Verification once built

- `apptainer exec pascalx.sif python -c "from PascalX import genescorer; genescorer.chi2sum()"`
- `apptainer exec mbat-combo.sif python -c 'import numpy, scipy, pandas; numpy.bitwise_count'` (numpy ≥ 2 is needed)
- A small end-to-end run (chr22) of PASCALX_REFPANEL_CONVERTER → PASCALX and MBAT_COMBO, both producing a non-empty `.genes.out`.
- Edit a `bin/` script and run again without rebuilding, to show that the change takes effect.

### Still to be decided

- Where the `.sif` files live: a shared cluster path or the work directory.
- **Licences** (checked 2026-11-13; not legal advice). Clarify these before a public or nf-core release:
  - ✅ **mBAT.combo R code** (resolved 2026-11-13). `bin/mbat_combo_fork.R` contained `ACATO`, `mbat_SVD` and `allele_flip_gwas_beta` copied verbatim from Share-AL-work/mBAT.combo, whose repo has **no licence**. They are replaced by `bin/mbat_combo.py`, written from the mathematics of the mBAT-combo paper (Li et al., Am J Hum Genet 2023) and the ACAT formula, not translated from the authors' functions; the R file is removed from `bin/`. Validation genome-wide on five PGC2 tasks: [validation.md](additional/validation.md#python-mbat-driver-clean-room-replacement-of-the-r-code). The other options (asking the authors for a licence, GCTA 1.95.4 `--mBAT-set-list`) are no longer needed.
  - **MAGMA:** `bin/magma` is tracked in git (since the first commit). MAGMA is free for academic use, but whether its licence allows redistribution has not been checked. Before going public, remove it from the repo **and from the history**, and let users install MAGMA themselves.
  - **PascalX:** the bundled `assets/pascalx-79ecec6.tar.gz` contains a `LICENSE`: **AGPLv3**. The earlier note "no explicit LICENSE" was wrong. Shipping it is allowed if the licence stays with it and our modification (the rsID patch applied by PASCALX_COMPILE) is marked and published. The MIT pipeline only calls PascalX as a separate program.
  - ✅ **GCTA** (resolved 2026-11-14): the source is GPLv3 (parts LGPL), the binaries are MIT. The pipeline no longer uses GCTA at all: fastBAT is computed in `bin/mbat_combo.py`, written from the fastBAT paper and black-box tests of the binaries, without reading or translating GCTA's fastBAT code ([pascalx_mbat_combo_internals.md](additional/pascalx_mbat_combo_internals.md#how-fastbat-was-reimplemented-licence-black-box-tests)). GCTA binaries are used only in the validation under `results_manual_test/`. Do not commit the 1.95.4 zip (100 MB, in the repo root, untracked).

## Faster BUILD_REPORT_DATA

It is a single task of about 1 hour at the very end of a run (see [resources_and_troubleshooting.md](additional/resources_and_troubleshooting.md)). It is the next candidate for shortening the wall time.

**Where the time goes** (analysed 2026-11-14, `results_mbat_combo` run of 2026-11-12, task `7e/c73cb9`: 231 score files, 28 mappings, 9 GB `.annot`, 18 source pickles, 3 GWAS, `--snp-lists`; phases from output file times):

| Phase | Time | Code |
|---|---|---|
| Read scores, then read every `.annot`, hash pairs, source bitmask, write `gene_snps.parquet` (2.9 GB) | ~48 min | `collect_scores`, `collect_mappings` loop |
| Pairwise mapping overlap (406 pairs of 13–21 M SNP hashes) | ~4.5 min | `collect_mappings`, end |
| `snp_pvalues.parquet`: re-reads the SNP column of `gene_snps.parquet` and hashes it again | ~14 min | `write_snp_pvalues` |

The script ran single-threaded (trace: ~100 % CPU) although `process_medium` gives it 6 CPUs.

**Done 2026-11-14 (options 1 and 2):**
- `write_snp_pvalues` gets the SNP hashes `collect_mappings` already holds, instead of re-reading `gene_snps.parquet`.
- The source pickles and the `.annot` files are processed by a fork pool (`--workers`, param `report_workers`, default 0 = task CPUs). Each worker writes one part file; the parent appends the parts in mapping order into `gene_snps.parquet`, so the row groups stay the same. `maxtasksperchild=1` keeps worker memory from piling up.
- Benchmark on the same inputs (task `7e/c73cb9`, 6 CPUs = 3 physical cores on exbio-cpu, 36 GB as in the pipeline):

| Phase | Old script | New, 6 workers |
|---|---|---|
| Scores + mappings + `gene_snps.parquet` | 55 min | 25 min (16.8 min in a run with 80 GB on another node) |
| Mapping overlap | 5 min | 6 min (not parallel) |
| `snp_pvalues.parquet` | 15 min | 2.5 min |
| **Total** | **75 min** | **34 min** |

- All 11 output files are identical (row by row, incl. the 602 M rows of `gene_snps.parquet`; `meta.json` except `created`).
- Memory: it passed under the 36 GB limit. sacct MaxRSS shows 37.7 GB because it adds up the RSS of the forked workers, which share the parent's arrays; the old script showed 26 GB. If a larger data set runs out of memory, lower `--report_workers`.
- Caveat: an open file on NFS cannot be unlinked cleanly (`.nfs*` file, `Device or resource busy`), so part files are read through a handle that is closed before the unlink.

**Still open:**
- The mapping overlap (406 pairs, ~6 min) still runs in one process; the same fork pool would split it.
- Option 3: scatter per mapping as its own Nextflow task, gathered by a small final task. Also lets `-resume` reuse unchanged mappings when rows are added; more wiring.
