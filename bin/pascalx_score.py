#!/usr/bin/env python3
"""Score genes with PascalX and write MAGMA ``.genes.out``

SNP sets from --mapping-annot or PascalX's own --window. NPARAM is written as 0,
ZSTAT is derived from P.

Mapping mode scores exactly the .annot SNPs on the gene's chromosome: the gene body is
not added (joint=False), and SNPs on other chromosomes (trans, from TOM or Hi-C) are
left out because PascalX computes LD per chromosome. With --bim they are counted per
gene in {out}.trans_snps.tsv (docs/additional/scoring_methods.md). Only mapped SNPs that are in the
GWAS are passed to PascalX (it would drop the others itself, after reading their genotypes),
which keeps the memory of large mappings down
"""
import argparse
import multiprocessing
import os
import tempfile

# One BLAS thread per PascalX worker, set before numpy is imported
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

# With --gpu, forked workers inherit the CUDA context and can deadlock, so main() uses
# 'spawn'. CPU runs keep 'fork', which shares the mapping copy-on-write

import pandas as pd
from scipy.stats import norm

from PascalX import genescorer


def parse_args():
    parser = argparse.ArgumentParser(description="Score genes with PascalX.")
    parser.add_argument("--refpanel-prefix", required=True, help="PascalX reference panel prefix.")
    parser.add_argument("--annotation", required=True, help="Gene annotation TSV (gene_id chr start end strand symbol).")
    parser.add_argument("--gwas", required=True, help="GWAS TSV with SNP and P columns (with header), from MAGMA_PASCALX_BASELINE_GWAS_CONVERTER.")
    parser.add_argument("--out", required=True, help="Output prefix (writes {out}.genes.out).")
    parser.add_argument("--num-samples", type=int, default=0, help="GWAS sample size (written to the N column).")
    parser.add_argument("--maf", type=float, default=0.05, help="Minor allele frequency cutoff.")
    parser.add_argument("--varcutoff", type=float, default=0.99, help="Variance cutoff for the LD approximation.")
    parser.add_argument("--parallel", type=int, default=1, help="Number of parallel workers.")
    parser.add_argument("--gpu", action="store_true", help="Use GPU (cupy) for linear algebra instead of CPU.")
    parser.add_argument("--window", type=int, default=0,
                        help="BP window added around each gene (0 = gene body only). Used when --mapping-annot is not provided.")
    parser.add_argument("--mapping-annot", default=None,
                        help="MAGMA .annot file with explicit SNP-to-gene mapping. "
                             "If omitted, PascalX uses its own window-based mapping.")
    parser.add_argument("--bim", default=None,
                        help="Reference .bim (SNP chromosomes); with --mapping-annot, SNPs on another "
                             "chromosome than their gene are dropped and counted.")
    parser.add_argument("--genes", default=None,
                        help="Optional gene list (Ensembl IDs, one per line, version suffix ignored); "
                             "only these genes are scored.")
    args = parser.parse_args()
    return args


def filter_annotation(annotation, genes_file, out_file):
    """Write the rows of the gene annotation whose gene is in genes_file to out_file"""
    with open(genes_file) as f:
        keep = {line.split()[0].split(".", 1)[0] for line in f
                if line.strip() and not line.startswith("#")}
    ann = pd.read_csv(annotation, sep="\t", header=None, dtype=str)
    ann = ann[ann[0].str.split(".", n=1).str[0].isin(keep)]
    if ann.empty:
        raise SystemExit(f"ERROR: none of the genes in {genes_file} is in {annotation}")
    ann.to_csv(out_file, sep="\t", header=False, index=False)
    print(f"Gene filter {genes_file}: {len(ann)} of {len(keep)} listed genes in the annotation")
    return out_file


def load_gene_positions(annotation):
    cols = ["gene_id", "chr", "start", "end", "strand", "symbol"]
    ann = pd.read_csv(annotation, sep="\t", header=None, names=cols, dtype=str)
    pos = {}
    for _, r in ann.iterrows():
        pos[r["gene_id"]] = (r["chr"], r["start"], r["end"])
    return pos


def norm_chr(c):
    """'chr1' / '1' -> '1', 'X' -> '23' (the .bim code)"""
    c = str(c).strip().replace("chr", "")
    return {"X": "23", "Y": "24", "MT": "26", "M": "26"}.get(c, c)


def read_annot(annot_file):
    """MAGMA .annot (gene <tab> chr:start:end <tab> snp1 snp2 ...) -> {gene: [snps]}"""
    sets = {}
    with open(annot_file) as fin:
        for line in fin:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            sets[fields[0]] = [snp for snp in fields[2:] if snp]
    return sets


def snp_chromosomes(bim, wanted):
    """{snp: chromosome} from the .bim for the SNPs in wanted"""
    out = {}
    for chunk in pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 1], names=["chr", "snp"],
                             dtype=str, chunksize=5_000_000):
        chunk = chunk[chunk["snp"].isin(wanted)]
        out.update(zip(chunk["snp"], chunk["chr"].map(norm_chr)))
    return out


def annot_to_mapping(sets, out_file, positions=None, snp_chr=None, trans_file=None, gwas_snps=None):
    """Write the one-pair-per-line ``gene_id <tab> snp_id`` format expected by PascalX
    load_mapping. With positions and snp_chr, trans pairs are left out and counted per
    gene in trans_file (counted on the full mapping). With gwas_snps, only pairs whose SNP
    is in the GWAS are written. Returns (pairs mapped, pairs written, trans pairs, genes
    with trans pairs)"""
    n_mapped = n = n_trans = 0
    trans_rows = []
    with open(out_file, "w") as fout:
        for gene, snps in sets.items():
            n_mapped += len(snps)
            if snp_chr is not None and gene in positions:
                gchr = norm_chr(positions[gene][0])
                trans = [snp for snp in snps if snp in snp_chr and snp_chr[snp] != gchr]
                if trans:
                    trans_rows.append((gene, len(snps), len(trans)))
                    n_trans += len(trans)
                    drop = set(trans)
                    snps = [snp for snp in snps if snp not in drop]
            if gwas_snps is not None:
                snps = [snp for snp in snps if snp in gwas_snps]
            for snp in snps:
                fout.write(f"{gene}\t{snp}\n")
                n += 1
    if trans_file is not None:
        pd.DataFrame(trans_rows, columns=["GENE", "NSNPS_MAPPED", "NSNPS_TRANS"]).to_csv(
            trans_file, sep="\t", index=False)
    return n_mapped, n, n_trans, len(trans_rows)


def main():
    args = parse_args()
    if args.gpu:
        # see the note at the top
        multiprocessing.set_start_method("spawn", force=True)

    scorer = genescorer.chi2sum(window=args.window, varcutoff=args.varcutoff, MAF=args.maf, gpu=args.gpu)
    scorer.load_refpanel(args.refpanel_prefix, parallel=args.parallel)
    if args.genes:
        # PascalX scores the genes of load_genome, so the filter goes into the annotation
        args.annotation = filter_annotation(args.annotation, args.genes, f"{args.out}.annotation.tsv")
    scorer.load_genome(args.annotation, cid=0, ccol=1, cstx=2, cetx=3, cs=4, csymb=0, header=False)
    scorer.load_GWAS(args.gwas, rscol=0, pcol=1, header=True, delimiter="\t")

    positions = load_gene_positions(args.annotation)
    if args.mapping_annot:
        mapping_file = f"{args.out}.mapping.tsv"
        sets = read_annot(args.mapping_annot)
        snp_chr = None
        if args.bim:
            snp_chr = snp_chromosomes(args.bim, {snp for snps in sets.values() for snp in snps})
        # Only SNPs of the GWAS: PascalX reads the panel genotypes of every mapped SNP of a
        # gene and only then drops the SNPs without a GWAS p-value, and it holds the whole
        # mapping in every worker. A large mapping (eQTL + Hi-C + TOM of 10,000 genes: 15 M
        # pairs, ~7 GB per process) ran the workers out of memory and the pool hung; the
        # scores are the same, as the dropped SNPs are never scored
        gwas_snps = set(scorer._GWAS)
        n_mapped, n_pairs, n_trans, n_genes = annot_to_mapping(
            sets, mapping_file, positions, snp_chr,
            f"{args.out}.trans_snps.tsv" if args.bim else None, gwas_snps)
        del sets
        print(f"Loaded {n_mapped} gene-SNP pairs from {args.mapping_annot}; "
              f"{n_pairs} with a GWAS SNP passed to PascalX")
        if n_trans:
            print(f"WARNING: {n_trans} gene-SNP pairs of {n_genes} genes lie on another chromosome "
                  f"than their gene; PascalX scores cis SNPs only, so they are left out "
                  f"(listed in {args.out}.trans_snps.tsv)")
        # joint=False: only the mapped SNPs, PascalX would otherwise add the gene body
        scorer.load_mapping(mapping_file, gcol=0, rcol=1, delimiter="\t", header=False, joint=False)
    else:
        print(f"No external mapping loaded — using PascalX's own window=±{args.window} bp.")

    result = scorer.score_all(parallel=args.parallel, nobar=True)
    snp_counts = {gene: count for gene, _p, count in result[0]}

    with tempfile.NamedTemporaryFile(mode="r", suffix=".txt", delete=False) as tmp:
        tmp_path = tmp.name
    scorer.save_scores(tmp_path)

    scores = pd.read_csv(tmp_path, sep=r"\s+", header=None, names=["GENE", "P"])
    scores = scores.dropna(subset=["P"])

    rows = []
    for _, r in scores.iterrows():
        gene = r["GENE"]
        if gene not in positions:
            continue
        chr_, start, stop = positions[gene]
        p = float(r["P"])
        p_clamped = min(max(p, 1e-300), 1.0 - 1e-15)
        zstat = float(-norm.ppf(p_clamped))
        rows.append({
            "GENE": gene, "CHR": chr_, "START": start, "STOP": stop,
            "NSNPS": snp_counts[gene], "NPARAM": 0, "N": args.num_samples,
            "ZSTAT": round(zstat, 5), "P": p,
        })

    df = pd.DataFrame(rows, columns=["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"])
    df.to_csv(f"{args.out}.genes.out", sep="\t", index=False)
    print(f"Wrote {len(df)} gene scores to {args.out}.genes.out")


if __name__ == "__main__":
    main()
