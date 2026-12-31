# Resources, run time and troubleshooting

How long each step takes and how much memory it needs, how the resources are configured on the exbio cluster, and known problems with their fixes.

## Run time and memory per step

Run `results_mbat_combo` of 2026-11-12:

- 77 analyses, 6 h 31 min wall time;
- 439 tasks ran, 163 came from the cache (all mapping steps were cached);
- source: `pipeline_info/execution_trace_2026-11-12_00-25-12.txt` (`realtime`, `peak_rss`).

| Step | Tasks | Median | Max | Peak RSS | Configured |
|---|---|---|---|---|---|
| MBAT_COMBO | 26 | 35 min | 1 h 22 min | 65.5 GB | 8 CPUs, 64 GB × attempt |
| MAGMA | 28 | 21 min | 1 h 28 min | 14.9 GB | `magma_num_workers` 16 |
| PASCALX (GPU) | 28 | 9 min | 25 min | 143.8 GB | GPU: 4 CPUs, 160 GB, 4 h |
| BUILD_REPORT_DATA | 1 | 1 h 06 min (34 min since 2026-11-14) | – | 21.8 GB | `report_workers` = task CPUs |
| SNP2GENE_TOM_NETWORK | 3 | 36 s | – | 4.9 GB | |
| SNP2GENE_MERGE, SNP2GENE_TOM, GENE_META, MultiQC | – | < 1 min | ~1 min | ≤ 7 GB | |

- **The expensive steps** were MBAT_COMBO and MAGMA in CPU time, and PascalX in memory.
- **mBAT chain since 2026-11-14** (fastBAT in Python, no GCTA; measured by hand on the five PGC2 tasks, 8 CPUs): MBAT_COMBO 3–7 min and 4.7–12.7 GB per task (configured: 8 CPUs, 32 GB × attempt); MBAT_COMBO_GWAS_CONVERTER 12 min and 10.8 GB, once per GWAS (24 GB × attempt); MBAT_COMBO_OUTPUT_CONVERTER ~2 s. Details: [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md#step-2--fastbat-mbat-and-acat-mbat_combo-mbat_combopy).
- **The end of a run:** BUILD_REPORT_DATA is a single task that only starts once everything else is done, so its time adds directly to the wall time. Since 2026-11-14 it processes the mappings in parallel: 75 → 34 min on the same inputs, identical output ([roadmap.md](../roadmap.md#faster-build_report_data)).
- **Resume:** Nextflow reuses a task when its script, input values and input files (path, size, modification time) are unchanged. Scripts in `bin/` are **not** part of the hash. After changing a `bin/` script, the module must change too (for example a comment), otherwise the old result is reused.

## Configuration on the cluster

| Item | Setting | Where |
|---|---|---|
| Partition | `exbio-cpu`; `slurm` profile with `maxForks 32` and `resourceLimits` 32 CPUs / 370 GB / 96 h | `custom_nextflow.config` |
| Hyperthreading | `--cpus-per-task=N` on exbio-cpu gives N/2 physical cores | – |
| Reference data | `/nfs/data/DyHealthNet/gwasgeneassociationtesting/` (1000G EUR, GENCODE v19, GTEx lookup) | `custom_nextflow.config` |
| Work directory | `/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/work` | `custom_nextflow.config` |
| Prebuilt environments | SNP2GENE_TOM_NETWORK (PyWGCNA, pip only), SNP2GENE_HIC | `custom_nextflow.config` |
| Live monitoring (optional) | Seqera Platform via `-with-tower`, added automatically when `TOWER_ACCESS_TOKEN` is set or `~/.nextflow/seqera_token` exists | `test_results/launch_pipeline.sbatch.sh` |

Live monitoring (2026-11-14): `api.cloud.seqera.io` is reachable from `norm` and from `exbio-cpu` nodes (HTTP 200).
Keep the token out of the repo (`custom_nextflow.config` and the sbatch script are tracked); store it in
`~/.nextflow/seqera_token` with `chmod 600`. Seqera receives run metadata (process names, task status, resources,
paths), not the data files. Considered alternative: nf-flowviewer (plugin + Docker server); rejected for now because it
is very young (1 star, 7 commits), Docker is not usable without root on `norm`, and the server would need a tunnel
from the compute node.

### PascalX

PascalX duplicates the GWAS and the SNP-gene mapping into **every** worker process. Memory therefore grows roughly as (number of workers + 1) × the size of GWAS + mapping. It does **not** grow with "4 GB per core", as the PascalX paper suggests.

- **GPU** (`pascalx_gpu = true`, the setting in `custom_nextflow.config`):
  - Settings: `exbio-gpu` with `--gres=gpu:1`, 4 workers, 160 GB, 4 h.
  - **Required:** it has to run on gpu02 (512 GB RAM). gpu01 only has 92 GB.
  - **Required:** the GPU nodes have no `/usr/local/bin/anaconda3`. `beforeScript` therefore puts `/opt/mambaforge/bin` on the `PATH`; without it the task fails with `conda: command not found`.
  - In the 2026-11-12 run the peak was 144 GB on gpu02.
- **CPU** (`pascalx_gpu = false`):
  - Settings: `exbio-cpu`, 16 workers × attempt, 80 GB × attempt, 20 h.
  - **Caution:** earlier CPU runs with 16 workers needed more than 160 GB for 10 kb mappings, and runs at 72–96 GB were killed for running out of memory. For CPU runs, size the memory from `sacct MaxRSS`.
  - **Do not use `compms-cpu-big`:** the `daisybio` QOS is not allowed on that partition, so jobs stay pending forever.
- **An OOM can look like a TIMEOUT:** the OOM killer kills single workers, and the multiprocessing pool then waits until the time limit. SLURM reports TIMEOUT, but the `.batch` step says OUT_OF_MEMORY.

### Memory measurements

Do not use `/usr/bin/time -v` for multi-process steps. It reports the largest single process, not the sum, and that is about 10× too low for MAGMA and PascalX. Use `sacct -j <id> --format=MaxRSS` (the batch step) or `peak_rss` from the trace instead.

## Known problems and fixes

| Symptom | Cause | Fix |
|---|---|---|
| Run hangs at "Waiting for file transfers" | NFS `copy_file_range` / async COPY when publishing | Start through `test_results/launch_pipeline.sbatch.sh`, which sets `LD_PRELOAD` to `nocopyoffload.so` |
| `TypeError: unhashable type: 'Series'` in BUILD_REPORT_DATA at the end of a run | Contradicting samplesheet rows collapse to the same analysis id | `checkSamplesheet()` now catches this before the first task ([usage.md](../usage.md#samplesheet-check)) |
| SNP2GENE_EQTL: "the eQTL file has GTEx v8 (b38) variant ids but no --lookup table" | GTEx v8 is hg38 | Set `--gtex_lookup_table` |
| `SNP2GENE_TOM_NETWORK`: "no tested soft-thresholding power reaches …" | The tissue does not fit a scale-free network | Set `tom_beta` in the samplesheet ([mapping_strategies.md](mapping_strategies.md#soft-thresholding-power-tom_beta)) |
| MBAT_COMBO log: "Skipping N genes without a usable SNP" | All SNPs of the set fail the allele / frequency / genotype checks (10–28 genes per PGC2 task) | Expected; these genes are not scored. Until 2026-11-14 GCTA fastBAT aborted on such sets with `std::bad_alloc` (exit 134), which `fastbat_run.py` handled by bisection; GCTA is no longer used |
| Boolean parameter on the command line fails in nf-schema (`--report_snp_lists`) | It is passed as a string | Set booleans through `-params-file` (JSON/YAML) |
| A change to a shared Python helper has no effect | The package `bin/utils/` shadows `bin/utils.py` on import | Edit both files |
| The log shows `ERROR org.pf4j … Different class loaders` at startup | A Nextflow plugin message | Harmless, ignore it |
