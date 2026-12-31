# nf-core specifications: summary

A condensed summary of the official nf-core specifications, for development work on this pipeline.
Source: [nf-co.re/docs/specifications](https://nf-co.re/docs/specifications/overview) and all its subpages, read on
2026-11-14. Only the official pages were used, kept close to their wording; condensing is still a selection, so when
in doubt the linked page is authoritative and may have changed since.

**Corrections of 2026-11-16** (independent nf-core audit by Codex, part 1, against the official pages, nf-core/tools
4.2.2 and nf-schema 2.6.1; raw report `test_results/codex_review_2026-11/raw/3_nfcore_audit_2026-11-16.md`,
git-excluded) are worked in below and marked "(audit 2026-11-16)". The main points: several rules were summarised as
MUST that are SHOULD; the strict rules for the shared nf-core/modules library apply to a pipeline's local modules only
as recommendations; release-review and lint details were missing ([section 6](#6-release-review-and-lint-details)).

Keywords follow [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119): **MUST** / **MUST NOT** = mandatory,
**SHOULD** / **SHOULD NOT** = strong recommendation, **MAY** = optional.

The specifications have four parts: [Pipelines](#1-pipelines), [Components](#2-components-modules-and-subworkflows)
(modules, subworkflows), [Configs](#3-configs-nf-coreconfigs), [Test data](#4-test-data), plus
[Review guidelines](#5-reviews).

## 0. General

- The rules are mandatory for anything contributed to nf-core and recommended best practice for any Nextflow project.
- A pipeline built with nf-core tools / the template but not part of nf-core **MUST NOT** be called
  `nf-core/<pipeline>`; it **SHOULD** be described as "using" nf-core, not "being" nf-core.
  `nf-core pipelines create` can generate a pipeline without nf-core branding.
- Violations found after a pipeline was added: the core team first tries to fix them with the maintainers; otherwise it
  recommends action to the steering committee (up to archiving or removal).
- The nf-core code of conduct takes precedence over everything else. If in doubt, ask in `#help` on Slack.

## 1. Pipelines

### 1.1 Requirements (MUST)

| Topic | Rule |
|---|---|
| [Nextflow](https://nf-co.re/docs/specifications/pipelines/requirements/nextflow) | Pipelines MUST be built with Nextflow (DSL2). |
| [Community owned](https://nf-co.re/docs/specifications/pipelines/requirements/community_owned) | You MUST be willing to work with other contributors; decisions by community consensus (final say: core team / steering); others MAY add features and make releases. Publication by the primary developers is explicitly allowed. |
| [Identity and branding](https://nf-co.re/docs/specifications/pipelines/requirements/identity_branding) | Owned by nf-core alone. The nf-core repo MUST be the primary development source and head repo; personal forks MUST show as forked *from* nf-core. New pipelines SHOULD be moved (not forked) to nf-core. Forks SHOULD disable issues, wiki and projects. |
| [Workflow specificity](https://nf-co.re/docs/specifications/pipelines/requirements/workflow_specificity) | Only one pipeline per data and analysis type; pipelines MUST NOT overlap. Different purpose → separate pipeline. Alternative tools for a comparable analysis SHOULD go into the existing pipeline. |
| [Workflow size](https://nf-co.re/docs/specifications/pipelines/requirements/workflow_size) | "Not too big, not too small": SHOULD have at least three processes; a new user SHOULD be able to run it after ten minutes of reading the docs; general enough for several groups, comprehensive enough for most of a primary analysis. |
| [Workflow name](https://nf-co.re/docs/specifications/pipelines/requirements/workflow_name) | Lower case, a–z only, no special characters, descriptive, MUST NOT clash with other data/analysis types. MUST be approved via nf-core/proposals. Refer to it as `nf-core/<name>` in written material. |
| [Use the template](https://nf-co.re/docs/specifications/pipelines/requirements/use_the_template) | MUST be built from the nf-core template, started with `nf-core pipelines create` (creates the git history and branches the template sync relies on). SHOULD follow nf-core conventions for file names and code locations. |
| [Software license](https://nf-co.re/docs/specifications/pipelines/requirements/mit_license) | MUST be MIT licensed. Scripts with a different or incompatible license MUST NOT be bundled (e.g. in `bin/`); such scripts SHOULD go to Bioconda. Custom scripts written for the pipeline MUST carry a license comment at the top matching the pipeline license. |
| [Bundled documentation](https://nf-co.re/docs/specifications/pipelines/requirements/documentation) | All docs MUST be in `docs/` of the main repo and hosted only on the nf-core website and GitHub (no readthedocs / GitHub pages). Required files: `README.md`, `docs/usage.md`, `docs/output.md`. Extra pages MAY go into `docs/usage/` or `docs/output/` (rendered as sub-pages; link them from `usage.md` / `output.md`). Markdown elsewhere in `docs/` is **not** rendered on nf-co.re (404 there, fine on GitHub). |
| [Docker support](https://nf-co.re/docs/specifications/pipelines/requirements/docker) | MUST run with `-profile docker` with all software satisfied. All containers MUST be pinned to specific, stable versions; tags like `latest`, `dev`, `master` MUST NOT be used. Tools SHOULD come from Bioconda / conda-forge; if a custom image is unavoidable, contact `@core-team`. |
| [CI testing](https://nf-co.re/docs/specifications/pipelines/requirements/ci_testing) | MUST have automated CI with GitHub Actions, plus AWS CI tests (`test` and `test_full`). MUST have a `test` profile that SHOULD run as much of the pipeline as possible with as tiny a data set as possible (meaningless output is fine). The tests must work outside the author's cluster, exercise the meaningful branches and commit a stable snapshot; a `test` / `test_full` profile or an nf-test file that only exists is not enough (audit 2026-11-16). |
| [Semantic versioning](https://nf-co.re/docs/specifications/pipelines/requirements/semantic_versioning) | Stable release tags via GitHub releases with a detailed changelog. Tags numeric only (no `v`), `[major].[minor].[patch]`. First release SHOULD be `1.0.0` (pre-releases strongly discouraged). See [1.4](#14-semantic-versioning-which-increment). |
| [Standardised parameters](https://nf-co.re/docs/specifications/pipelines/requirements/parameters) | SHOULD reuse option names of other pipelines for comparable options (e.g. `--input`, `--genome`) and they SHOULD behave the same (`--input` usually takes a `.csv` samplesheet). |
| [Single command](https://nf-co.re/docs/specifications/pipelines/requirements/single_command) | One pipeline per repo; one `main.nf` as the single entry point. Several "tracks" selected by config are fine; using another nf-core pipeline's output as input is fine. All parts MUST run via `nextflow run nf-core/<pipeline>` without a specific file name. |
| [Keywords](https://nf-co.re/docs/specifications/pipelines/requirements/keywords) | SHOULD have excellent documentation and GitHub Topics set on the repo (used for categorisation and search on the website). |
| [Pass lint tests](https://nf-co.re/docs/specifications/pipelines/requirements/linting) | MUST NOT have failures in `nf-core pipelines lint`. Lint MUST run in GitHub Actions CI and pass before release. Tests MAY be ignored in `.nf-core.yml` only in exceptional cases agreed with the community. |
| [Credits and acknowledgements](https://nf-co.re/docs/specifications/pipelines/requirements/acknowledgements) | Original authors of reused work MUST be acknowledged. SHOULD: tell them (Slack) and ask how they want credit; obey the license (e.g. CC-BY attribution); link the original repo; keep existing credits intact; report and fix bugs upstream. |
| [Minimum inputs](https://nf-co.re/docs/specifications/pipelines/requirements/minimum_inputs) | MAY accept many inputs but SHOULD run with as few as possible. SHOULD auto-generate missing reference files (e.g. build an index from a FASTA) and SHOULD optionally accept prebuilt ones. |
| [Git branches](https://nf-co.re/docs/specifications/pipelines/requirements/git_branches) | Latest stable release MUST be on `master` **or** `main` (either name is allowed, a second stable branch is not needed; audit 2026-11-16); no further pushes there after a release (SHOULD). Development MUST be on `dev` (SHOULD be the default branch until the first release; that default-branch rule is separate from the `dev` MUST). A `patch` branch MAY be merged directly into `master` for minor fixes. `TEMPLATE` MUST contain only vanilla template code (used for template sync). |
| [RO-Crate](https://nf-co.re/docs/specifications/pipelines/requirements/ro_crate) | MUST ship its own Research Object Crate (`ro-crate-metadata.json`, generated by nf-core/tools). It describes the pipeline, not runs; for run provenance use the nf-prov plugin. |

### 1.2 Recommendations (SHOULD)

| Topic | Rule |
|---|---|
| [Use Conda](https://nf-co.re/docs/specifications/pipelines/recommendations/bioconda) | All software SHOULD be packaged with Bioconda or conda-forge. Reasons: many users cannot use Docker/Singularity; BioContainers / Seqera Containers build images from conda packages automatically (Seqera Containers can bundle several packages, also for ARM); automation detects new releases and updates modules. All Bioconductor packages are on Bioconda. Anyone can package a tool (help: `#bioconda`). |
| [File formats](https://nf-co.re/docs/specifications/pipelines/recommendations/file_formats) | SHOULD use modern community-accepted formats; genomics pipelines SHOULD write CRAM by default with a `--bam` option. |
| [Testing](https://nf-co.re/docs/specifications/pipelines/recommendations/testing) | SHOULD use nf-test for pipeline-level tests; tests for local modules/subworkflows RECOMMENDED. MUST have pipeline tests that work with `-profile test`. See [1.3](#13-pipeline-nf-test-layout). |
| [DOIs](https://nf-co.re/docs/specifications/pipelines/recommendations/dois) | Each release SHOULD get a Zenodo DOI (automatable via GitHub linkage). |
| [Cloud compatible](https://nf-co.re/docs/specifications/pipelines/recommendations/cloud_compatible) | SHOULD explicitly support cloud execution and use the free nf-core cloud tests (template has the code). SHOULD publish cloud cost/performance benchmarks where possible. |
| [Publication credit](https://nf-co.re/docs/specifications/pipelines/recommendations/publication_credit) | Publications/talks SHOULD credit the nf-core community and cite Ewels et al. 2020 (Nat Biotechnol 38:276, [doi:10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x)) and Langer et al. 2025 (Genome Biology 26:228, [doi:10.1186/s13059-025-03673-9](https://doi.org/10.1186/s13059-025-03673-9)). At minimum thank nf-core in the acknowledgements; the community MAY be a consortium co-author (core@nf-co.re as contact). Significant contributors SHOULD be considered as co-authors (ICMJE criteria; favour inclusivity); announce paper plans in the pipeline Slack channel. |
| [Build with the community](https://nf-co.re/docs/specifications/pipelines/recommendations/build_with_community) | SHOULD propose and discuss a pipeline *before* building it, not offer a finished one (find collaborators, avoid duplicates, adjust early). |
| [Custom Docker images](https://nf-co.re/docs/specifications/pipelines/recommendations/custom_containers) | If a tool is not on Bioconda/BioContainers, contact `@core-team`; preferably mirror the image to `quay.io/nf-core` (request in `#request-core`) and make it public there. |

### 1.3 Pipeline nf-test layout

From the [testing recommendation](https://nf-co.re/docs/specifications/pipelines/recommendations/testing):

- `nf-test.config` in the repo root: `testsDir` = repo root; `workDir` = `$NFT_WORKDIR` or `.nf-test`; extra config
  `tests/nextflow.config`; default profile `test`; files that trigger a full test run (`nextflow.config`,
  `nf-test.config`, `conf/test.config`, `tests/nextflow.config`); plugins (`nft-utils`, optionally `nft-bam`,
  `nft-vcf`, …).
- `tests/nextflow.config` holds nf-test-specific requirements only, **no** parameters or options.
- `tests/.nftignore` lists files with unstable content.
- `tests/default.nf.test` (or `main.nf.test`) runs `-profile test`; the snapshot (`*.nf.test.snap`) is the expected
  output. Further test files hold related tests of one set-up each, named after it
  (`alignment-pair-end.nf.test`, `alignment-single-end.nf.test`, `default.nf.test`).
- `params.outdir` = `$outputDir`; use `nft-utils` (`getAllFilesFromDir`) to collect outputs; snapshot the number of
  succeeded tasks (`workflow.trace.succeeded().size()`), the versions YAML with the Nextflow version removed
  (`removeNextflowVersion(...)`), all stable file names (`stable_name`, ignoring `pipeline_info/*.{html,json,txt}`)
  and all files with stable content (`stable_path`, honouring `.nftignore`).
- Run the tests, rerun to check the snapshot is stable; put files that stay unstable into `.nftignore`, or read them
  with a plugin (BAM/CRAM: `nft-bam` readsMD5, VCF: `nft-vcf` variantsMD5).
- Empty lists in the snapshot leave trailing whitespace; a ternary such as
  `stable_path.isEmpty() ? 'No files with stable names' : stable_path` avoids it.

### 1.4 Semantic versioning: which increment

Pick the highest matching category (Major > Minor > Patch); if in doubt, go higher.

- **Major** (not backwards compatible): renamed / deprecated parameters; samplesheet changes (adding, dropping or
  renaming mandatory columns); major output format or directory changes (e.g. BAM → CRAM, changed TSV headers);
  removed features or tools; dependency upgrades that need module output changes or parameter changes. A major
  release can consist of breaking changes only.
- **Minor** (backwards compatible features): new parameters / options; new optional or default processes that do not
  change user interaction with earlier steps; new output files or metrics without changing existing ones; new input
  formats while keeping old ones; performance improvements that do not touch the interface (e.g. refined default
  CPU/memory); more docs or examples; a template update.
- **Patch**: bug fixes that do not change user interaction; fixed operator logic so a process gets the right inputs;
  missing arguments added (without changing output types or structure); container rebuild with the same tool
  version; typos; metadata (README, CONTRIBUTING); log message / error handling tweaks; small optimisations.

### 1.5 Very Important Pipelines (extra tier)

[Very Important Pipelines](https://nf-co.re/docs/specifications/pipelines/very_important_pipelines) are widely adopted
pipelines selected by the core team (no fixed thresholds). All normal requirements apply, plus recommendations:
an active co-developer team, a GitHub team, `CODEOWNERS`, open regular dev meetings, release milestones, a developer
Slack channel separate from user support; regular review of default configs; template and tool versions within two
releases of current; test coverage above 80 %; issue advisories for known problems; an nf-core bytesize talk; a logo,
a metro map declared with `manifest.diagram`, extended docs, every output described, practical tutorials.

## 2. Components (modules and subworkflows)

**Scope (audit 2026-11-16):** the component specifications are written for the shared nf-core/modules library. For
the local modules and subworkflows of a pipeline (`modules/local/`) they are recommendations: the pipeline testing
page *recommends* local module tests, while library components have stronger MUSTs (CI, stub test, snapshot). A
passing `nf-core pipelines lint` is no proof that every local module meets the library specification. Reviewers of a
release do look at local modules ([section 6](#6-release-review-and-lint-details)).

### 2.1 Modules

**General** ([page](https://nf-co.re/docs/specifications/components/modules/general))

- All mandatory and optional input files MUST be in the input channel definitions.
- Mandatory non-file arguments SHOULD be value channels (e.g. `lib_type` in `salmon/quant`).
- All optional non-file tool arguments MUST come via `task.ext.args` (string), set in `modules.config` as a closure
  so `-c` configs can override it:
  ```groovy
  ext.args   = { [ '--quiet', params.k ? "-k ${params.k}" : '' ].minus('').join(' ') }
  ext.prefix = { "${meta.id}" }
  ```
  Sample-specific values go into `meta` and then into `ext.args` (`ext.args = { "--id ${meta.id}" }`).
- Granularity (SHOULD, with justified exceptions such as piping or batching; a helper script plus shell setup is not
  automatically a multi-tool module; audit 2026-11-16): one module = one command or subcommand (`<tool>` or
  `<tool>/<subtool>`); flag-selected exclusive modes
  MAY use the flag as subtool name (`angsd/docounts`); sub-sub-commands are appended (`aws/s3ls`).
- Pipeable tools SHOULD be separate modules unless piping saves run time or storage (e.g. `bwa mem | samtools view`).
  Multi-tool modules (including batch modules using `xargs` / `parallel`) burden maintainers: keep them local where
  possible; chain tools in the order of the name.
- Every tool in a module MUST have at least one `${args}`; numbered by position in the pipe: `args`, `args2`,
  `args3`, … A tool with two positional option sets MAY get two args.
- Modules SHOULD take meta maps on file inputs (`tuple val(meta), path(x)`), named `meta`, `meta2`, `meta3`, …
  Custom hardcoded meta keys MUST NOT be used; only `meta.id`, `meta.single_end`, `meta.strandedness` (new modules
  SHOULD NOT use `meta.strandedness`; use `ext.args`). If a pipeline really needs a hardcoded key, use
  `nf-core modules patch` (the `.diff` is version-controlled and survives `nf-core modules update`).
- Compressed I/O SHOULD be used (`.fastq.gz`, `.bam`). Tools without gzip support: stream via pipes
  (`gzip -cdf $in | tool | gzip > $out`) or named pipes (`mkfifo`); decompress to disk only if the tool reads the
  input more than once.
- **Versions**: every tool's version MUST be reported, without a leading `v` (or a 40-char git SHA for unversioned
  software). Modules SHOULD use the `topic` output qualifier, one channel per tool with a unique emit name:
  ```groovy
  tuple val("${task.process}"), val('fastqc'), eval('fastqc --version | sed "/FastQC v/!d; s/.*v//"'), emit: versions_fastqc, topic: versions
  ```
  Tools without a CLI version use `val('1.2.3')` (plus a `// WARN` comment to bump it with the container). Modules
  using `template` still write `versions.yml` (HEREDOC) but MUST send it to the `versions` topic. `sed` tips:
  `sed '1!d'`, `sed '/pattern/!d; s/x//'`, `|&` for stderr, `|| true` for non-zero exits.
  (Audit 2026-11-16:) the version *report* is the MUST; the `topic` qualifier is a SHOULD for plain modules (legacy
  `versions.yml` is no general failure, tools 4.2.2 lint only warns), and a MUST only for the routing of templated
  modules. **MultiQC exception:** MultiQC must not emit into a `versions` topic that its own input depends on, or the
  graph can deadlock (the upstream nf-core MultiQC module does not); keep this when migrating.
- The `when` statement MUST NOT be changed; use `ext.when` in config (`ext.when = !params.skip_x`). (Audit
  2026-11-16:) the Nextflow strict-syntax migration deprecates process `when:` in favour of config `process.when`;
  the two sources are in transition, so follow the template release that is chosen.
- Capture STDOUT/STDERR with `tee` and the forced redirect `2>|` (nf-core sets `noclobber`):
  `tool ... 2>| >(tee ${prefix}.stderr.log >&2) | tee ${prefix}.stdout.log`.
- Tools with wrong exit codes: `tool ... || test -s ${prefix}.summary` (or `grep -c`).
- Scripts (any language) longer than ~20 lines go into a module template: `templates/<module_name>.<ext>`, called via
  `template 'x.R'`; escape Nextflow variables as in `script:`. Template or inline script MUST write a `versions.yml`
  of the standard structure with the base language and all relevant packages. Very large script content SHOULD be
  packaged externally as a tool.
- **Stubs**: a `stub:` block MUST exist in every module (also templated ones), with the same variables (`prefix`) and
  version code; at least one `touch`ed file per output channel (mandatory and optional), ideally mirroring the real
  file names; gzip stubs via `echo | gzip > ${prefix}.txt.gz` (touched `.gz` breaks nf-test's parser).

**Naming** ([page](https://nf-co.re/docs/specifications/components/modules/naming-conventions))

- Directory lower case without punctuation (`modules/nf-core/bwa/mem/`); process upper case `BWA_MEM`.
- Parameters and channels: snake_case (lower case); functions: camelCase.
- Output files SHOULD be only `${prefix}` + suffix. If input and output could share a name, raise an error
  (`if ("$bam" == "${prefix}.bam") error "..."`) or set a default prefix like `"${meta.id}_sorted"`.

**Input/output** ([page](https://nf-co.re/docs/specifications/components/modules/input-output-options))

- Path inputs MUST be declared for all possible files; directly associated files MAY share a channel (BAM + BAI);
  generic auxiliary files (references) MAY get a dedicated channel.
- Mandatory non-file inputs SHOULD be `val` inputs (documented in `meta.yml`); non-required options go via
  `ext.args`. Exactly-one-of options: one string argument, or one channel with a check
  (`error "One and only one argument required"`).
- Random seed: if the tool accepts one, SHOULD be an optional `val` input; pass it only when given (`[]` = no seed
  argument); if also in `ext.args`, `ext.args` SHOULD win.
- Every output channel MUST emit with a named extension (`path "*.txt", emit: txt`); optional outputs SHOULD be
  `optional: true`; one channel per output file type (with meta), alternative formats of the same purpose share one
  channel (`path("*.{bai,crai}"), emit: index`).
- Optional inputs: pass `[]` (`MY_MODULE(cram, [])`).

**Parameters** ([page](https://nf-co.re/docs/specifications/components/modules/module-parameters))

- The module SHOULD only define input and output files as command-line parameters.
- Do not assume pipeline `params` reach the module; use value input channels.
- Threads via `task.cpus` (`--threads $task.cpus`); per-sample logic (single/paired end) inside the process.

**Resources** ([page](https://nf-co.re/docs/specifications/components/modules/resource-requirements))

- A resource label from the template MUST be set. Since nf-core/tools 4.1.0: exactly one bundled label
  (`process_single`, `process_low`, `process_medium`, `process_high`) plus optional modifier labels
  (`process_long`, `process_low_memory`, `process_high_memory`). Precedence follows the order of `withLabel` blocks in
  the config (modifiers come after bundled ones), not the order in the process. (Audit 2026-11-16:) nf-core/tools
  4.2.2 lint still warns when a process has more than one recognised label, also for the valid
  `process_high` + `process_long`; keep correct modifiers, the warning is a tools/docs discrepancy.
- Single-threaded tools: consider `process_single` unless they need much RAM. Piped multi-threaded tools: assign CPUs
  per tool.
- GPU: modules SHOULD detect a GPU via `task.accelerator` and SHOULD NOT set `accelerator` themselves; pipelines set
  only `accelerator.request` (e.g. `accelerator = 1`); `accelerator.type` MUST NOT be hardcoded in pipeline config;
  tools taking a GPU count SHOULD get `task.accelerator.request`.

**Software** ([page](https://nf-co.re/docs/specifications/components/modules/software-requirements))

- Declare software via the `container` directive (Singularity: `depot.galaxyproject.org`, Docker: `biocontainers/…`);
  `nf-core modules create` fills it in for single-tool BioContainers.
- If on Conda: an `environment.yml` next to `main.nf`, passed to `conda`; pin channel and version
  (`bioconda::bwa=0.7.17`), not the build.
- Multi-tool containers: search with `mulled-search` (galaxy-tool-util); new ones via a PR to BioContainers'
  multi-package-containers (`hash.tsv`).
- GPU modules MAY ship GPU containers: single container (preferred), dual CPU/GPU container switched on
  `task.accelerator` with a separate `environment.gpu.yml` (CPU `environment.yml` unchanged), or a vendor container
  (guard against conda profiles). Build with Wave, provide Docker and Singularity URLs, pin `cuda-version` exactly,
  emit the CUDA version on the versions topic.
- Software not on Bioconda: a `Dockerfile` MUST be in the module directory.

**Documentation (`meta.yml`)** ([page](https://nf-co.re/docs/specifications/components/modules/documentation))

- MUST exist next to `main.nf`. Keywords lower case, findable (domain, data type, function), not only the tool name;
  multi-tool modules add `multi-tool` and all subtools.
- `tools` lists every tool, each with `args_id` (`"$args"`, `"$args2"`, …).
- Inputs/outputs: one entry per channel (1:1, never combine channels); split tuples (meta separate); document every
  meta map; types only map, file, directory, string, boolean, integer, float, list; useful descriptions of the
  content; patterns as Java globs; mark Mandatory / Optional; bio.tools ID and EDAM ontology URLs SHOULD be given.

**Formatting** ([page](https://nf-co.re/docs/specifications/components/modules/formatting))

- Code MUST be free of Nextflow warnings/errors: `NXF_SYNTAX_PARSER=v2 nextflow lint modules/nf-core/<module>`
  (strict syntax v2 becomes default in Nextflow 26.04). Typical fixes: delete unused `def args` in stubs; declare
  variables with `def`; name closure parameters (`{ meta, file -> file.name }`, not `it[1]`); `.each{}` instead of
  `for` loops.
- Otherwise format with `nextflow lint -format -harshil-alignment` (Harshil Alignment).

**Testing** ([page](https://nf-co.re/docs/specifications/components/modules/testing))

- Tests SHOULD run in the nf-core/modules CI with test data; at minimum a stub test MUST run (empty outputs +
  versions). Tests need not run standalone in a pipeline. Meaningless output is fine as long as the tool does not fail.
- One snapshot per test with all assertions; SHOULD include all output channels, at minimum check files exist
  (`assert snapshot(process.out).match()`); no md5sums of empty files except in stubs.
- `assertAll()` with at least one success assertion and versions in the snapshot; test each input/output type.
- Tags: `modules`, `modules_nfcore`, `<tool>`, `<tool>/<subtool>`, and every dependent module.
- Test names describe data and set-up (`"homo_sapiens - [fastq1, fastq2] - bam"`).
- Data via `params.modules_testdata_base_path + '...'` with `checkIfExists: true`; reuse the modules branch of
  nf-core/test-datasets.
- `ext.args` from a single `tests/nextflow.config` (`params { module_args = '' }`,
  `withName: 'MODULE' { ext.args = params.module_args }`, nothing else), applied per test with
  `config './nextflow.config'`; dynamic args are written resolved in the test params.
- GPU: separate `main.gpu.nf.test`, tagged `gpu` / `gpu_highmem`, `nextflow.gpu.config` with `accelerator = 1`, same
  assertions as CPU, real + stub test.
- Unsupported test profiles go into `.github/skip_nf_test.json` (sorted).

### 2.2 Subworkflows

- **General**: a logical analysis unit with at least two modules (MUST). Emits a `versions` channel collecting all
  tool versions.
- **Naming**: `<file-type>_<operation…>_<tool…>` (e.g. `bam_sort_stats_samtools`), skipping routine steps (indexing),
  collapsing tightly linked steps (`fasta_binning_concoct`); long, conditional or changing chains are named by purpose
  (`fastq_qc_trim_filter_setstrandedness`). Lower-case directory. Parameters and channels snake_case, functions
  camelCase. Inputs prefixed `val_` (single value) or `ch_` (meta + file); outputs named after the main file (`bam`,
  not `ch_bam`).
- **Input/output**: all possible input files in `take:`; every output emitted with a named extension; optional inputs
  as `[]`.
- **Parameters**: MUST NOT assume parent-workflow `params`; use value input channels.
- **Documentation** (SHOULD; audit 2026-11-16): a structure comment on each `take:` / `emit:` channel
  (`// channel: [ val(meta), path(bam) ]`) and the structure in the `meta.yml` description.
- **Formatting**: same strict-syntax lint as modules; Harshil Alignment.
- **Testing**: as for modules (stub test minimum; snapshot all outputs or at least check existence; `assertAll()`
  with success + versions; tags `subworkflows`, `subworkflows_nfcore`, `<subworkflow-name>` and each tool/subtool;
  descriptive names; `modules_testdata_base_path`; one `nextflow.config` with per-module `ext.args` params;
  `.github/skip_nf_test.json`).

## 3. Configs (nf-core/configs)

Applies to institutional configs in nf-core/configs; also the reference for writing good cluster configs. The
publication rules do not apply to a private `-c` config such as a cluster config (audit 2026-11-16).

- **Permission and policy**: hosting SHOULD be approved by the infrastructure admins (MUST for sensitive-data
  clusters; MAY be marked unofficial). Configs SHOULD reflect and document local policies (e.g. partition rules; if
  running Nextflow on login nodes is not allowed, document an sbatch example).
- **Sensitive / offline**: document data-governance rules; use a local container registry. Offline clusters SHOULD
  point `singularity.cacheDir` / `apptainer.cacheDir` to a cache filled with `nf-core pipelines download`, set
  `params.igenomes_ignore = true` and give local reference paths.
- **Scope**: one config per cluster or infrastructure type (MAY cover linked HPCs; sub-configs then MUST go into a
  subdirectory with the config's base name, loaded with `includeConfig()`). Institutional configs MUST work with any
  pipeline and SHOULD NOT set resources via `withName` / `withLabel`; they SHOULD set `resourceLimits`,
  `beforeScript`, `clusterOptions`, `runOptions`. Pipeline-specific configs MAY change resource defaults and SHOULD
  provide local references.
- **Naming and files**: short lower-case name (letters, digits, `_` only), institution prefix for several systems
  (`mpcdf_raven`). Files: `conf/<name>.config` + `docs/<name>.md` (pipeline-specific:
  `conf/pipeline/<pipeline>/<name>.config` + `docs/pipeline/<pipeline>/<name>.md`), registered in
  `nf-core_custom.config`.
- **Required content**: a current maintainer; params `config_profile_description`, `config_profile_contact`
  (`Name (@github)`), `config_profile_url`; `process.resourceLimits = [memory:…, cpus:…, time:…]`. Optional `max_*`
  params mirroring `resourceLimits` for old pipelines. Custom params MUST be documented and listed in
  `validation.ignoreParams`.
- **Strict syntax**: MUST be strict-syntax compliant: no top-level `def` variables (use `params.x`; `def` inside a
  closure is allowed by Nextflow, audit 2026-11-16), conditional values in a
  closure with `.call()`, no functions, no `switch`; ternary for simple conditions, `if/else` for larger ones;
  environment variables via `System.getenv('USER')`; conditional `includeConfig({ ... }.call())` allowed.
- **Documentation**: MUST explain use on that infrastructure (loading Nextflow, `module load`, `conda activate`,
  offline steps), MUST describe mandatory params / env vars, MUST NOT contain generic info (installing Nextflow);
  copy-pasteable test-profile commands RECOMMENDED. The institution doc MUST link to the pipeline-specific config docs
  and SHOULD list common optional environment variables (audit 2026-11-16).
- **Maintenance**: the contact maintains, tests and merges changes; hands over if they lose access. Core/maintainer
  teams MAY make minor compatibility fixes, MUST NOT make major ones without the maintainer. Deprecation = deleting
  all files of the config: by the maintainer if nobody takes over or the system is decommissioned; by the community
  only for repo-wide problems, after contacting the maintainer, adding a warning to `config_profile_description` and
  waiting two months.

## 4. Test data

- Contributed test data goes to [nf-core/test-datasets](https://github.com/nf-core/test-datasets); components MUST
  reuse it where possible. (Audit 2026-11-16: not every data set must live there; the `test_full` template allows
  direct public sources such as SRA. What counts: public access, a reusable licence, small reproducible fixtures.)
- SHOULD NOT duplicate existing data; derive files from existing ones (e.g. index an existing FASTA instead of
  uploading an index). Modules MUST reuse existing files where at all possible; otherwise ask in `#modules`.
- As small as possible, aggressively sub-sampled; MUST NOT exceed GitHub's file size limit.
- MUST be public with a license allowing reuse.
- SHOULD be described in the branch README (source, generation, license); module test data MUST have a README entry.
- Organise by the existing structure (discipline / organism / platform / format); name derived files after the
  upstream file (`genome.fasta` → `genome.<ext>`).
- Data too large or needing a local database: test with the stub feature (example: `gtdbtk/classify`).

## 5. Reviews

- **Request reviews** actively on Slack: `#request-review` (general), `#release-review-trading` (releases). Others MAY
  fix lint errors and improve the PR.
- **Rapid merge**: merge SHOULD happen promptly after one approval with no open concerns. Release PRs to `master`
  MUST have two approvals; first-release pseudo-PRs MUST have at least one review from the core or maintainer team.
  After major changes during review, a second review SHOULD be requested. Strong reservations SHOULD be a
  "request changes" review, not just a comment. (Audit 2026-11-16:) these two approvals and the core/maintainer
  review of the first release are the operative rule; a 2025 retreat blog proposed fewer reviews but is not the
  specification. A release also needs lint and full-test gates and a completed version, date and changelog
  ([nf-core release procedure](https://nf-co.re/docs/contributing/release-procedure)).
- **Scope**: outdated "request changes" reviews MAY be dismissed by the author once resolved; approved PRs with open
  questions MAY be merged after answering them reasonably; a PR stuck on a reviewer who never re-reviews MAY be merged
  after 3 months with an independent approval.
- **Commits**: merge commits preferred (verbose history, easy merges); squashing is acceptable if the PR team
  prefers. Feature branches SHOULD be deleted right after merge (enable auto-delete).

## 6. Release-review and lint details

Added on 2026-11-16 from the audit (part 1). Most are review expectations or tools checks, not all RFC MUSTs.

- **Pipeline release review** ([checklist](https://nf-co.re/docs/contributing/reviewing-pull-requests/review_checklists/pipeline-release)):
  authorship in the headers of custom scripts; accurate schemas, defaults and enums; complete `CITATIONS.md`;
  every output described in `docs/output.md`; contributors in the manifest; snake_case parameters and booleans
  that default to `false` where sensible.
- **Component review** ([checklist](https://nf-co.re/docs/contributing/reviewing-pull-requests/review_checklists/component)):
  runs offline, no implicit database downloads; works with the container's shell and entrypoint; optional outputs
  covered by tests; efficient temporary files; `meta.yml` correct in content, not only valid against the schema.
- **Lint checks** (nf-core/tools 4.2.2): `environment.yml` and `meta.yml` schema validation, dependencies sorted
  alphabetically, no module with both a `Dockerfile` and an `environment.yml`, imports consistent with
  `modules.json`, container metadata consistent with the configs, template files unchanged, RO-Crate and README in
  sync. Some only warn or repair, some apply only to imported components.
- **Lint is not read-only:** the RO-Crate sync rewrites mismatches even without `--fix`, the environment lint sorts
  dependencies, the container-config lint writes temporary files, and lint may call Nextflow. Run it only on a copy.
- **Parameter types:** nf-schema v2 changed how CLI values are typed ([nf-core blog](https://nf-co.re/blog/2026/parameter-types)).
  Schema validation is separate from how workflow code converts values, so a plugin bump does not restore the old
  truthiness of strings. This pipeline documents the `-params-file` workaround for boolean params
  ([usage.md](../usage.md)).
- **Accurate as written** (the audit says not to "correct" these): a missing RO-Crate is a MUST although the lint
  only warns; `meta.yml` is the real file name; `1.0.0dev` is a development version, not a malformed tag.

## Checklist for this repository

A quick list of the MUST items that a pipeline repo has to satisfy, taken from the sections above:

- [ ] Nextflow DSL2, built from the nf-core template, `TEMPLATE` / `dev` / `main` (or `master`) branches
- [ ] MIT license; license header in custom `bin/` scripts; no incompatibly licensed scripts bundled
- [ ] `README.md`, `docs/usage.md`, `docs/output.md`; docs only on GitHub / nf-co.re
- [ ] `-profile docker` works; all containers pinned (no `latest` / `dev`)
- [ ] GitHub Actions CI incl. `nf-core pipelines lint` without failures; `test` and `test_full` profiles
- [ ] nf-test pipeline test with `-profile test` that runs outside our cluster, with a stable snapshot
- [ ] Numeric semantic version tags, GitHub release + changelog
- [ ] `ro-crate-metadata.json`
- [ ] Single `main.nf` entry point
- [ ] Acknowledge reused work
- [ ] Every tool's version reported

Recommended for the local modules (library MUSTs, see the scope note in [section 2](#2-components-modules-and-subworkflows)):
resource label, `ext.args` for optional args, versions on the `versions` topic (MultiQC excepted), stub block,
`meta.yml`, strict-syntax lint clean, module tests.
