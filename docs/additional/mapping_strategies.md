# SNP-to-gene mapping strategies

A mapping decides **which SNPs belong to a gene**. How a gene's SNPs are then turned into a gene p-value is a separate step; see [scoring_methods.md](scoring_methods.md).

**Required** means the mapping does not run without it. **Recommended** means the default or the tested choice.

## How mappings are combined

```
                 ┌────────────────┐
  positional ──▶ │ SNP2GENE_MERGE │
  eQTL       ──▶ │   (union of    │──▶  <mapping>.annot  ──▶  every gene-scoring method
  Hi-C       ──▶ │    SNP sets)   │
  TOM        ──▶ │                │
                 └────────────────┘
```

- **Per row:** a strategy is switched on by filling in its samplesheet columns and skipped by leaving them empty.
- **Union:** SNP2GENE_MERGE combines the SNP sets of all active strategies into one `.annot` per unique combination. A strategy that is not used enters SNP2GENE_MERGE as a `SKIP_*` placeholder.
- **Reuse:** rows with identical mapping parameters get the same MD5-based id. An expensive mapping is therefore computed once and reused by every trait that refers to it.

## Overview

| Strategy | Switched on by | Required in addition | What it does |
|---|---|---|---|
| Positional | `pos_window_up`, `pos_window_down` (bp) | `--bfile_prefix` (its `.bim`), `--gtf_file` | SNPs within a window around the gene body |
| eQTL | `eqtl_tissue_file` | `--gene_id_col`, `--var_id_col` (column indexes of the eQTL file); `--gtex_lookup_table` for GTEx v8 (hg38) | SNPs that are eQTLs of the gene |
| Hi-C | `hic_path` (`.bedpe`) | `--bfile_prefix` (its `.bim`), `--gtf_file`; `hic_*_col` (defaults are the bedpe columns 0–5) | SNPs in a region that is in contact with the gene region |
| TOM (nMAGMA) | `tom_expression_file` **or** `tom_pairs_file` | **`eqtl_tissue_file` in the same row** | eQTL SNPs passed on between strongly co-expressed genes |

The pipeline stops early with a `FATAL` message when:

- `--bfile_prefix` (or `--bim_file`) or `--gtf_file` is missing;
- a TOM row has no eQTL file;
- a row sets both `tom_expression_file` and `tom_pairs_file`.

## Positional

- **Recommended:** 0 kb / 0 kb, i.e. only SNPs inside the gene. This is what MAGMA and nMAGMA use by default.
- Larger windows (10 or 50 kb) add genes and SNPs, but they also bring in neighbouring signal. In the 2026-11-12 run, the agreement between methods was slightly lower with 10/50 kb windows (see [scoring_methods.md](scoring_methods.md#how-well-the-methods-agree)).
- **Chromosome codes:** GTF, BIM, Hi-C and eQTL chromosomes are compared as PLINK codes (`X` = 23, `Y` = 24,
  `XY` = 25, `M`/`MT` = 26; `chr` prefix ignored, `clean_chr()` in `bin/snp_matching.py`). Until 2026-11-16 the
  positional and Hi-C mappings compared GTF `X` with BIM `23` and silently mapped **no chrX gene** (EUR panel:
  933,348 chrX SNPs; GENCODE v19: 2,392 chrX genes). Now chrX genes are mapped; MAGMA and the baselines score them
  when the GWAS has chrX SNPs. PascalX and mBAT still score autosomes only (`gene_annotation.tsv`).

## eQTL

- **Input:** a tissue eQTL file, e.g. GTEx `*.signif_variant_gene_pairs.txt.gz`.
- **Required:** the column indexes `--gene_id_col` and `--var_id_col`. `custom_nextflow.config` sets them, together with `--eqtl_pval_col` and `--tss_dist_col`, for the GTEx layout.
- **Required for GTEx v8:** v8 is hg38 and needs `--gtex_lookup_table` to translate it to hg19. Without it, SNP2GENE_EQTL stops with "the eQTL file has GTEx v8 (b38) variant ids but no --lookup table". In our test, 99 % of the variants were translated and 95 % of those were found in the panel.
- **Optional:** `eqtl_pval_thresh` and `eqtl_tss_thresh` filter the eQTLs. `eqtl_tss_thresh` applies to the
  **absolute** TSS distance (GTEx `tss_distance` is negative upstream; until 2026-11-16 upstream eQTLs always passed).
  If no pair survives the filters, SNP2GENE_EQTL stops with a clear error.
  - For GTEx `signif_variant_gene_pairs`, a p-value filter of 0.05 removes nothing, because the file only contains significant pairs. This was checked in the nMAGMA reproduction.
- **Matching:** GWAS and eQTL variants are matched to the panel by chromosome, position and allele pair, independent of allele order and strand. The GWAS converter and SNP2GENE_EQTL logs report how many variants matched as-is, after an allele swap, after a strand flip, or not at all.

## Hi-C

- **Input:** chromatin interactions as `.bedpe`, `.bedpe.gz` (header line optional; extra columns are kept, so
  `hic_*_col` can point anywhere), `.cool` or `.mcool` (with `hic_resolution`). Other suffixes stop the run. The GTF
  may be gzipped. Checked with small fixtures 2026-11-16; before, `.cool` and gzipped files failed in the chunk
  runner and a column after the score shifted the read.
- **Coordinates:** BEDPE and cool anchors are 0-based half-open `[start, end)`, BIM positions 1-based, so a SNP is
  in an anchor when `start < pos ≤ end`. Until 2026-11-16 `pos = start` counted too, which put every SNP on a bin
  border into both neighbouring bins: 4,972 of the 25,063,419 EUR panel SNPs (0.02 %) at 5 kb (3DIV) resolution.
- **How it works (as in H-MAGMA):** a SNP in one anchor is linked to a gene whose region overlaps the other anchor.
- **Anchor type** (`hic_anchor`, default `promoter`): the gene region the other anchor has to overlap.
  - `promoter` = 2 kb upstream of each TSS;
  - `exon`;
  - `both`, as in H-MAGMA.
- **Comparing anchor types:** rows that differ only in `hic_anchor` are separate mappings, so one run can compare them (example: `assets/samplesheet_hic_anchor.csv`).
- **Optional:** `hic_max_interaction_distance`, `min_hic_score`, `hic_promoter_upstream` / `_downstream` and `hic_resolution`.
  `hic_max_interaction_distance` limits the span from the outer edge of one anchor to the outer edge of the other,
  independent of anchor order; when it is set, **interchromosomal contacts are dropped** (no distance exists). Without
  it, all contacts are kept (since 2026-11-16; before, reversed anchors and trans contacts always passed).
- **SNP ids:** the Hi-C mapping uses the BIM's own SNP ids, like the other mappings. Ids rebuilt from A1/A2 would miss SNPs, because the A1/A2 order in a BIM follows allele frequency, not REF/ALT.
- **Report:** SNP2GENE_HIC also writes the linked regions of each gene (`hic_<id>.regions.tsv`, same pass over the Hi-C file) for the report's locus plot; they enter the bundle with `--report_snp_lists`.

## TOM: the nMAGMA co-expression network

This is the co-expression part of [nMAGMA](https://doi.org/10.1093/bib/bbaa298) (Yang, Chen & Zhao, *Briefings in Bioinformatics* 2020). It runs in two stages:

1. **`SNP2GENE_TOM_NETWORK`** computes a WGCNA topological overlap matrix (TOM) from a tissue expression matrix. It keeps every gene pair with TOM ≥ `tom_threshold` (0.15 in the paper).
   - This is the Python port of nMAGMA's `Calcu_TOM_extract_signifgenepairs.R`.
   - On GTEx Cortex with the same β it gives the identical 25,662 pairs as the R version (TOM correlation 1.0).
   - It runs once per expression matrix and is then reused across every trait and every eQTL setting. It takes about 36 s and 5 GB per tissue.
2. **`SNP2GENE_TOM`** passes eQTL SNPs along those pairs. For each pair, **both** genes get the union of both genes' eQTL SNPs. A gene without eQTLs of its own therefore inherits its partner's.
   - Because this works on eQTL SNPs, the row also needs `eqtl_tissue_file`.

**Alternative:** `tom_pairs_file` takes a finished pair list instead (`gene1_name`, `gene2_name`, `tom_val`), for example nMAGMA's published `*_signifgenepairs.txt`. **Recommended for a 1:1 reproduction of the paper**, because the published networks cannot be rebuilt exactly from GTEx v8 (see below).

### Expression matrix format (required)

A TSV with **genes in rows** (first column = gene id) and **samples in columns**:

```
Description   GTEX-1117F-3226-SM-5N9CT   GTEX-111FC-3126-SM-5GZZ2   ...
MT-RNR2       78170.0                    56000.0                    ...
```

- **Use all genes.** The pipeline keeps the top 20 % most variable genes itself (`--tom_variance_quantile 0.8`).
- **Gene ids** may be symbols or Ensembl ids. SNP2GENE_TOM translates symbols to Ensembl ids using the GENCODE GTF.
  - Unknown symbols are skipped and counted in the log.
  - It is worth checking that count: a GTF much older than the expression data does not know newer symbols.

### Soft-thresholding power `tom_beta`

**Default:** leave the column empty. The pipeline then picks the **lowest** power whose **signed** scale-free fit −sign(slope)·R² reaches `--tom_rsquared_cut` (0.85), the same way R's WGCNA does.

If no power reaches the cutoff:

- SNP2GENE_TOM_NETWORK stops and prints the fit for each power.
- The full fit table is in `<outdir>/snp2gene_tom_network/<id>.sft.tsv`.
- Set `tom_beta` in the samplesheet explicitly for that row.

**Why the sign matters.** PyWGCNA's own selection ignores the sign of the slope.

- It can therefore accept power 1. Power 1 has a positive slope, so the network is not scale-free.
- When nothing passes, PyWGCNA falls back to the lowest power.
- In a run on 2026-11-11, Hippocampus ran with β = 1 and gave **59.6 million** pairs, which links almost every gene with every other.

**Fit on the GTEx v8 matrices** (`expression/shz/`, as of 2026-11-12):

| Tissue | Best signed R² | Automatic β | `tom_beta` used | Pairs (TOM ≥ 0.15) |
|---|---|---|---|---|
| Liver | ≥ 0.85 | 13 | empty (auto) | – |
| Pancreatic islets GSE164416 | ≥ 0.85 | 13 | empty (auto) | – |
| Cortex | 0.76 | none | **18** | 137,703 |
| Hippocampus | 0.63 | none | **20** | 80,727 |
| Small Bowel | 0.71 | none | **20** | 53,919 |

- The fixed values follow `nMAGMA_TOM/README`, which reports the β closest to the published nMAGMA pairs: about 18 for Cortex, about 20 for Small Bowel and above 20 for Hippocampus.
- 20 is the largest power tested.
- They are set **only** in `assets/samplesheet_mbat_combo.csv` and are not pipeline defaults.

**Recommendation:** for tissues without a scale-free fit, set `tom_beta` explicitly and look at the `.sft.tsv`. Do not lower `--tom_rsquared_cut` across the board, because that also changes the β of the tissues that do fit.

### TOM parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--tom_threshold` (column `tom_threshold`) | 0.15 | Minimum TOM for a pair (the paper's value) |
| `--tom_cut_height` | 110000 | Cut height for removing outlier samples (nMAGMA's value) |
| `--tom_rsquared_cut` | 0.85 | Target R² for choosing β automatically |
| `--tom_variance_quantile` | 0.8 | Keeps the 20 % most variable genes |

## Example: comparing what each mapping adds

```csv title="samplesheet.csv"
gwas_phenocode,gwas_file,num_samples,pos_window_up,pos_window_down,eqtl_tissue_file,tom_expression_file,tom_beta
afib_pos,/data/afib.tbl,1030836,0,0,,,
afib_pos_eqtl,/data/afib.tbl,1030836,0,0,/data/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz,,
afib_pos_eqtl_tom,/data/afib.tbl,1030836,0,0,/data/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz,/data/GTEx_v8_Cortex_Expression.txt,18
```

Each row adds one step to the row before it, so the difference between neighbouring rows shows what that step contributes. Rows 2 and 3 need `--gtex_lookup_table`, because the eQTL file is GTEx v8.
