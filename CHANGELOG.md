# nf-core/gwasgeneassociationtesting: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

Initial release of nf-core/gwasgeneassociationtesting, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- `--bfile_prefix`: the PLINK reference panel as `<prefix>.bed/.bim/.fam`. It replaces `--bfile_dir`, which listed a folder and so did not work with remote URLs. `--bim_file` defaults to `<bfile_prefix>.bim` and is only needed to map against a different `.bim`.

### `Fixed`

### `Dependencies`

### `Deprecated`
