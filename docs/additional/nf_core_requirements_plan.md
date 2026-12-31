# nf-core requirements: gap analysis and plan

Status of nf-core/gwasgeneassociationtesting against the official nf-core specifications, and the work needed to meet
them. Checked on 2026-11-29 against the specifications copied from nf-co.re (`docs/additional/nf_core_full_specifications.txt`)
and `nf-core pipelines lint` (nf-core/tools 4.2.2, run on a copy of the repository because lint rewrites files).
A condensed summary of the specifications is in [nf_core_specifications.md](nf_core_specifications.md).

Keywords follow [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119): **MUST** = mandatory, **SHOULD** = strong
recommendation. Rules for modules and subworkflows are MUSTs for the shared nf-core/modules library and
recommendations for a pipeline's own `modules/local` and `subworkflows/local`.

## Summary

The pipeline is not yet ready for acceptance. Its core (DSL2, template structure, documentation, parameter schema,
MIT licence file) is in good shape: 235 of 239 lint tests pass. Six hard blockers remain:

1. Third-party code with an incompatible or closed licence is bundled (`bin/vegas2v2`, the PascalX archive, `bin/magma`).
2. `-profile docker` cannot work: 15 of 23 modules have no container.
3. The tests only run on our cluster (about 6 GB of local data); `test_full` is still the template placeholder.
4. The required git branches `dev` and `TEMPLATE` are missing.
5. Prior work and tools are not credited (`CITATIONS.md`, README, manifest).
6. `nf-core pipelines lint` has 4 failures.

Phases 0 to 3 below cover every hard requirement: about 3 to 4 weeks of work, depending mostly on how fast the
licence and container questions are settled.

## Pipeline requirements

| Requirement | Level | Status | Finding |
|---|---|---|---|
| Nextflow (DSL2) | MUST | ✅ | |
| Community owned | MUST | ✅ | organisational commitment, nothing to change in the code |
| Workflow size | SHOULD | ✅ | well over three processes |
| Workflow name | MUST | ✅ | `gwasgeneassociationtesting`: lower case, a–z only. The current GitHub repository name is misspelled (`nf-core-gwasgeneassocationtesting`). |
| Single command | MUST | ✅ | one `main.nf`; PascalX is compiled inside the pipeline |
| Semantic versioning | MUST | ✅ for now | `1.0.0dev`, no release yet. `CHANGELOG.md` is still the empty template. |
| RO-Crate | MUST | ~ | `ro-crate-metadata.json` exists but is out of date (lint rewrote it) |
| Bundled documentation | MUST | ~ | `README.md`, `docs/usage.md` and `docs/output.md` exist. Seven further pages in `docs/` are not rendered on nf-co.re (only `docs/usage/` and `docs/output/` are) and would return 404. |
| Use the template | MUST | ~ | built from template 4.0.2 (first commit `ca0e655`), but there is no `TEMPLATE` branch, so template syncs cannot work |
| Pass lint tests | MUST | ❌ | 4 failures (see [Lint result](#lint-result)) |
| Software licence | MUST | ❌ | see [Licences](#licences) |
| Docker support | MUST | ❌ | see [Containers](#containers) |
| CI testing | MUST | ❌ | see [Tests and test data](#tests-and-test-data) |
| Git branches | MUST | ❌ | only `main` and feature branches (`magma`, `vegas2`); no `dev`, no `TEMPLATE`; `manifest.defaultBranch = 'master'` does not match |
| Credits and acknowledgements | MUST | ❌ | see [Credits](#credits) |
| Identity and branding | MUST | ❌ (expected) | the repository is `DyHealthNet/nf-core-gwasgeneassocationtesting`. Development MUST move to the nf-core GitHub organisation; personal or institutional repositories then show as forks of it. |
| Workflow specificity | MUST | ? | a `gwasgeneassociationtesting` branch exists on nf-core/test-datasets, which suggests an accepted proposal; to be confirmed. The scope has to stay clearly separate from nf-core/gwas (running the association study itself). |
| Standardised parameters | SHOULD | ~ | `--input` and `--outdir` follow the convention. `--gtf_file` differs from the common `--gtf`; `normalize_max_workers` and `norm_pval_col` are names left over from the removed NORMALIZE module. |
| Minimum inputs | SHOULD | ~ | ~~`--bim_file` is required next to `--bfile_dir`, although the panel folder already contains the `.bim`~~ Done (2026-12-25): `--bfile_dir` replaced by `--bfile_prefix`, `--bim_file` defaults to `<prefix>.bim` |
| Keywords (GitHub topics) | SHOULD | ? | can only be set on the nf-core repository |

### Lint result

`nf-core pipelines lint`: 235 passed, 4 ignored (configured in `.nf-core.yml`), 3 warnings, **4 failed**.

- Failures (`files_unchanged`): `assets/nf-core-gwasgeneassociationtesting_logo_light.png`,
  `docs/images/nf-core-gwasgeneassociationtesting_logo_light.png`,
  `docs/images/nf-core-gwasgeneassociationtesting_logo_dark.png` and `docs/README.md` differ from the template.
- Warnings: no `manifest.diagram`; README contains the `zenodo.XXXXXXX` placeholder (expected before the first
  release); `.nf-core.yml` says nf-core/tools 4.2.1 instead of 4.2.2.

### Licences

The spec says other scripts MUST NOT be bundled if they have a different or incompatible licence, and the pipeline's
own scripts MUST carry a licence header matching the pipeline.

| File | Licence | Problem |
|---|---|---|
| `bin/vegas2v2` | GPL-3.0 | incompatible with MIT, MUST NOT be bundled |
| `assets/pascalx-79ecec6.tar.gz` | AGPL-3.0 | incompatible with MIT, MUST NOT be bundled |
| `bin/magma` (7 MB binary) | closed source, academic licence | not open source; redistribution terms unverified |
| 22 of 26 own files in `bin/` (incl. `bin/utils/`) | none stated | MIT header missing; only `mbat_combo.py`, `mbat_combo_gwas_converter.py`, `mbat_combo_output_converter.py` and `snp_matching.py` have one |

### Containers

- 15 of 23 local modules have no `container` directive: `build_report_data`, `gene_meta`, `magma`, `mbat_combo`,
  `mbat_combo_gwas_converter`, `mbat_combo_output_converter`, `mean_snp_pvalue`, `pascalx`, `pascalx_compile`,
  `pascalx_refpanel_converter`, `snp2gene_hic`, `snp2gene_tom_network`, `vegas2`, `vegas2_mapping_converter`,
  `vegas2_output_converter`.
- The other 8 use `quay.io/biocontainers/pandas:1.5.2`, while their `environment.yml` asks for pandas ≥ 2.2, so conda
  and Docker run different software.
- Most `environment.yml` files are unpinned or use version ranges.
- No container or Dockerfile exists for MAGMA, vegas2v2, PascalX or PyWGCNA.

### Tests and test data

- ~~`conf/test.config` and `assets/samplesheet_test.csv` use only `/nfs/data/...` paths. The test needs about 6 GB
  (`EUR.bed` 3.2 GB, GENCODE GTF 1.2 GB, `EUR.bim` 0.85 GB, GTEx lookup 0.8 GB); four files exceed GitHub's 100 MB
  limit. The test cannot run on GitHub Actions or AWS.~~ Done (2026-12-26): every input is from nf-core/test-datasets (about 28 MB).
- ~~`conf/test.config` raises the limits to 8 CPU / 72 GB / 4 h; the GitHub runners have 4 CPUs.~~ Done (2026-12-26): 4 CPU / 15 GB / 1 h.
- `conf/test_full.config` still points at the template's viralrecon data, so the required AWS `test_full` cannot run.
  `README.md` mentions `assets/samplesheet_test_full.csv`, which no longer exists.
- ~~The test-datasets branch `gwasgeneassociationtesting` holds only the repository skeleton; provenance and licences
  of the test data (AFib GWAS, GTEx v8, GSE86189 Hi-C, 1000 Genomes, GENCODE) are not documented.~~ Done (2026-12-26):
  nf-core/test-datasets#2456 added the data, the scripts that made it and a README with every source.
- `tests/nextflow.config` switches on micromamba for the exbio cluster; CI installs miniconda instead.
- ~~`bfileTrio()` finds the panel with a glob in `--bfile_dir`, which does not work with remote URLs.~~ Done (2026-12-25): `--bfile_prefix` takes the trio directly, also as URLs.
- Snapshot: no task count (`workflow.trace.succeeded().size()`), `assert workflow.success` sits outside `assertAll`,
  and the md5s of the compiled PascalX libraries will differ between Docker, Singularity and conda.
- Only one test scenario. Untested: meta-analysis rows (GENE_META), PascalX `native` mode, `tom_pairs_file`,
  `--pascalx_refpanel_dir`. No stub test.

### Credits

- `CITATIONS.md` lists MultiQC as the only pipeline tool. Missing at least: MAGMA, H-MAGMA, nMAGMA, PascalX, VEGAS2,
  GCTA (fastBAT, mBAT, mBAT-combo), WGCNA / PyWGCNA, PLINK, GTEx, GENCODE, 1000 Genomes, pandas, NumPy, SciPy.
- Code reused or translated from other projects MUST credit its authors: the H-MAGMA and nMAGMA R scripts (translated
  to Python), GCTA's fastBAT / mBAT (reimplemented), PascalX and vegas2v2 (shipped).
- README "Credits" and "Citations" and `manifest.contributors` in `nextflow.config` are still template TODOs.

## Modules and subworkflows

Recommended for local components; reviewers check them, and several are needed for a stub test.

| Topic | Finding |
|---|---|
| `when:` | none of the 23 modules has `when: task.ext.when == null \|\| task.ext.when`, so `ext.when` has no effect |
| Optional arguments | 8 modules read `params.*` directly instead of `task.ext.args` (build_report_data, magma, magma_pascalx_baseline_gwas_converter, pascalx, snp2gene_eqtl, snp2gene_hic, snp2gene_tom_network, vegas2_gwas_converter); 19 have no `$args` |
| Custom meta keys | 13 modules build the command from custom meta keys (e.g. `snp2gene_hic`: score, dist, up, down, res, anchor) |
| Stubs | 19 modules have no `stub:` block |
| `meta.yml` | only 4 of 23 modules have one; `mbat_combo/meta.yml` omits the `gene_status` output |
| Versions | all modules use `versions.yml` instead of the `versions` topic channel; `pascalx_compile` reports no version; `snp2gene_hic` omits cooler; `pascalx_refpanel_converter` reports plink as `v1.90b…` (leading `v`) |
| Labels | `pascalx` uses `process_xhigh`, which is not a template label |
| Nextflow warnings | implicit `it` in gene_meta, magma and pascalx_refpanel_converter; `projectDir` inside three PascalX processes |
| Tests | no module or subworkflow has its own nf-test |
| Subworkflows | 4 of 5 use `params.*` (run_mbat_combo, run_pascalx, snp2gene for `storeDir`, the utils subworkflow); `run_magma` contains one module (minimum two); none has a `meta.yml` |
| Dead code | `modules/local/summarize_gene_scores/` contains only an `environment.yml` |

Already fine: upper-case process names, lower-case directories, `meta` as the meta map name, a label on every module,
pinned tags on the containers that exist, one output channel per file type, structure comments on every subworkflow
`take`/`emit`, a `versions` emit in every subworkflow, the template's CI workflows and `nf-test.config`.

## Plan

### Phase 0: decisions and coordination (now, mostly outside the code)

- [ ] Confirm the proposal status in nf-core/proposals and the pipeline's Slack channel
- [ ] MAGMA: clarify the licence (may it be redistributed in a container?) and whether a Bioconda package exists
- [ ] vegas2v2 and PascalX: decide on a Bioconda / conda-forge recipe (preferred) or a container mirrored to
      `quay.io/nf-core` via `#request-core`
- [ ] Plan the move of the repository to the nf-core organisation; fix the name typo at the same time

### Phase 1: quick wins (about 1 day)

- [ ] Create `dev` and `TEMPLATE` (`TEMPLATE` from the vanilla template commit); fix `manifest.defaultBranch`
- [ ] Fix the 4 lint failures (restore the template logos and `docs/README.md`, or agree an exception with the core team)
- [ ] `.nf-core.yml`: nf-core/tools 4.2.2; add `manifest.diagram` (the metro map already exists in `docs/images/`)
- [ ] MIT licence header in the 22 own `bin/` files that lack one
- [ ] Complete `CITATIONS.md`, the README credits and citations, and `manifest.contributors`
- [ ] Move the extra documentation pages into `docs/usage/` or `docs/output/` and link them from `usage.md` / `output.md`
- [x] Delete `modules/local/summarize_gene_scores/`
- [ ] Move cluster-specific files (`run_nftest.sh`, `custom_nextflow.config`, the micromamba block in
      `tests/nextflow.config`) out of the repository or into an nf-core/configs institutional profile
- [ ] Regenerate the RO-Crate

### Phase 2: licences and containers (largest blocker; about 1–2 weeks including external steps)

- [ ] Remove `bin/magma`, `bin/vegas2v2` and `assets/pascalx-79ecec6.tar.gz` from the repository and install them
      through conda / containers (outcome of phase 0)
- [ ] Pin every `environment.yml` to exact versions
- [ ] Build matching Docker and Singularity images (Seqera Containers) and add `container` directives to all 15 modules
- [ ] Replace the `pandas:1.5.2` containers so conda and Docker run the same versions
- [ ] Full run with `-profile docker` and with `-profile singularity`

### Phase 3: test data and CI (about 4–6 days)

- [x] Build a tiny test set (panel, GTF, GWAS, eQTL, Hi-C, expression; every file well below 100 MB) with
      `make_test_data.py`: 100 sampled genes, about 28 MB
- [x] Upload it to the `gwasgeneassociationtesting` branch of nf-core/test-datasets, with a README on source,
      generation and licence of each file (nf-core/test-datasets#2456)
- [x] `conf/test.config` and the test samplesheet: URLs via `params.pipelines_testdata_base_path`; limits 4 CPU / 15 GB / 1 h
- [x] Take the PLINK panel as a prefix or three files instead of a folder glob, so remote URLs work
- [ ] Stable snapshot: deterministic pickles, no compiled PascalX files, task count, `workflow.success` inside `assertAll`
- [ ] `conf/test_full.config` with public full-size data and a `samplesheet_test_full.csv`; run the AWS full test

### Phase 4: component quality (recommended; can be done step by step, about 1–2 weeks)

- [ ] `when:` in every module; fix the Nextflow warnings and `process_xhigh`
- [ ] Optional arguments through `ext.args` instead of `params.*`; custom meta keys into `ext.args` closures or `val` inputs
- [ ] `stub:` blocks for the remaining 19 modules and a pipeline `-stub` test
- [ ] Versions through the `versions` topic channel; versions for `pascalx_compile` and cooler
- [ ] `meta.yml` for every module and subworkflow
- [ ] Subworkflows: `params.*` into inputs; `run_magma` folded into the workflow or extended to two modules
- [ ] nf-tests for local modules and subworkflows; further pipeline tests (meta-analysis rows, PascalX native,
      `tom_pairs_file`, `--pascalx_refpanel_dir`)

### Phase 5: release

- [ ] Fill in `CHANGELOG.md`
- [ ] Request reviews on Slack (`#request-review`); the release PR needs two approvals
- [ ] Release `1.0.0` (numeric tag, no `v`), GitHub release, Zenodo DOI in the README
