#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""fastBAT, mBAT and mBAT-combo on the pipeline's .annot SNP sets.

GCTA --mBAT-combo only takes gene windows, so it cannot use distal eQTL / Hi-C / TOM
SNPs. This script scores arbitrary SNP sets from one LD matrix per set:
  P_fastBAT    sum of the SNP chi2 (b/se)^2 after LD pruning at r^2 > --fastbat-r2,
               null = sum_j lambda_j chi2_1 over the eigenvalues of the pruned LD
               (Bakshi et al., Sci Rep 2016); p value by exact numerical inversion
  P_mBAT       truncated-eigen quadratic form of the z scores (Li et al., AJHG 2023);
               eigenvalues tied at the cut are kept together (--eigen-tie-tol)
  P_mBATcombo  ACAT (equal weights) of P_fastBAT and P_mBAT
Written from the papers and black-box tests of the GCTA binaries, no GCTA code.
Details and validation: docs/additional/pascalx_mbat_combo_internals.md, docs/additional/validation.md.
"""
import os

# One BLAS thread per worker; the workers are the parallelism. Must precede numpy.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import multiprocessing as mp
import re
import sys
import time

import numpy as np
import pandas as pd
import scipy.linalg
from scipy.stats import chi2

COLUMNS = ["Gene", "Chr", "Start", "End", "No.SNPs", "SNP_start", "SNP_end", "TopSNP",
           "TopSNP_Pvalue", "No.Eigenvalues", "Chisq_mBAT", "P_mBATcombo", "P_mBAT",
           "Chisq_fastBAT", "P_fastBAT"]
EIG_TOL = 1e-10
# Eigenvalues closer than this (relative to the largest) count as tied at the mBAT cut
TIE_TOL = 1e-9
MAX_FREQ_DIFF = 0.2
# Palindromic SNPs with a MAF above this are dropped (strand not resolvable); 0.5 = keep all
AMBIGUOUS_MAF = 0.4
# Stop when more than this share of the scorable genes fails
MAX_FAILED_FRACTION = 0.01
READ_ROWS = 2_000_000


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------- mBAT

def n_eigen(lam, prop):
    """Number of leading eigenvalues (descending) that explain more than prop of the
    positive sum, extended over eigenvalues tied with the last one kept: a cut inside a
    group of equal eigenvalues would make the statistic depend on the eigensolver"""
    if prop >= 1:
        return len(lam)
    c = np.cumsum(lam)
    k = min(int(np.searchsorted(c, prop * c[-1], side="right")) + 1, len(lam))
    tol = TIE_TOL * lam[0]
    while k < len(lam) and lam[k - 1] - lam[k] <= tol:
        k += 1
    return k


def mbat_stat(lam, vec, z, prop):
    """Quadratic form z' U_k diag(1/lambda_k) U_k' z over the top-k eigenpairs.
    lam / vec: eigenpairs of the LD matrix, any order. Returns (k, chisq, p)."""
    keep = lam > EIG_TOL
    lam, vec = lam[keep], vec[:, keep]
    order = np.argsort(-lam, kind="stable")
    lam, vec = lam[order], vec[:, order]
    if len(lam) == 0:
        raise ValueError("no positive eigenvalue")
    k = n_eigen(lam, prop)
    proj = vec[:, :k].T @ z
    stat = float(np.sum(proj * proj / lam[:k]))
    return k, stat, float(chi2.sf(stat, k))


# --------------------------------------------------------------------------- fastBAT

def _ld_hits(x, r2_cut, block):
    """Pairs i < j with r^2 > r2_cut, one row block at a time: yields (ii, jj) per block, so
    only a block x n correlation slice is held, never the full edge list"""
    n = len(x)
    for lo in range(0, n, block):
        hi = min(n, lo + block)
        r = x[lo:hi] @ x[lo:].T                              # rows lo..hi, columns lo..n
        hit = r * r > r2_cut
        hit[:, :hi - lo] &= np.triu(np.ones((hi - lo, hi - lo), dtype=bool), 1)
        ii, jj = np.nonzero(hit)
        if len(ii):
            yield ii + lo, jj + lo


def fastbat_prune(x, setpos, r2_cut, block=256):
    """LD pruning of fastBAT. x: standardised genotypes (rows = SNPs, unit norm), setpos:
    position of each row in the set as listed. A pair with r^2 > r2_cut drops one SNP:
    SNPs are ranked by their number of such partners in the set (fewest first, ties in
    set order) and of each pair the later-ranked SNP is dropped. This reproduces GCTA
    fastBAT on single sets (black-box tests, docs/additional/validation.md). Returns a keep mask.
    Two passes over the correlation blocks (partner counts, then drops): memory stays
    O(block x n) even when most pairs are in LD"""
    n = len(x)
    keep = np.ones(n, dtype=bool)
    if n == 1:
        return keep
    deg = np.zeros(n, dtype=np.int64)
    for ii, jj in _ld_hits(x, r2_cut, block):
        deg += np.bincount(ii, minlength=n) + np.bincount(jj, minlength=n)
    if not deg.any():
        return keep
    rank = np.empty(n, dtype=np.int64)
    rank[np.lexsort((setpos, deg))] = np.arange(n)
    for ii, jj in _ld_hits(x, r2_cut, block):
        keep[np.where(rank[ii] > rank[jj], ii, jj)] = False
    return keep


def _saddle_d(lam, x):
    """d = 1 - 2s at the saddle point s of K(s) = -1/2 sum log(1 - 2 lam s), lam scaled to
    max 1: root of sum lam / ((1 - lam) + lam d) = x. Newton in log d, bisection guarded;
    the root lies in [1/x, n/x]."""
    t_lo, t_hi = np.log(1.0 / x), np.log(len(lam) / x)
    t = 0.5 * (t_lo + t_hi)
    for _ in range(200):
        d = np.exp(t)
        den = (1.0 - lam) + lam * d
        f = np.sum(lam / den)
        g = np.log(f / x)
        if g > 0:
            t_lo = t
        else:
            t_hi = t
        slope = -np.sum(lam * lam * d / (den * den)) / f        # d log f / d t
        tn = t - g / slope
        if not t_lo < tn < t_hi:
            tn = 0.5 * (t_lo + t_hi)
        if abs(tn - t) <= 1e-15 * max(1.0, abs(t)):
            return np.exp(tn)
        t = tn
    return np.exp(t)


def wchisq_sf(lam, x, h=0.15, gamma=0.5, tol=1e-18, max_u=400.0):
    """P(sum_j lam_j chi2_1 > x), lam > 0.

    Exact numerical inversion of the moment generating function (Bromwich integral)
    on the parabola s = c + alpha tau^2 + i tau through the saddle point c of the
    cumulant generating function, which opens to the right around the branch cuts;
    the trapezoid rule converges geometrically there, and the factor exp(K(c) - c x)
    is taken out; on the test bank (1-3,000 eigenvalues, p down to 1e-300, 50-digit
    mpmath references, docs/additional/validation.md) the relative error was <= 3e-13."""
    lam = np.asarray(lam, dtype=float)
    lam = lam[lam > 0]
    if not x > 0 or len(lam) == 0:
        return 1.0
    lmax = lam.max()
    lam, x = lam / lmax, x / lmax
    if len(lam) == 1:
        return float(chi2.sf(x, 1))
    # Limits outside double range: Q >= chi2_1 (largest lam = 1), so P(Q < x) <= P(chi2_1 < x),
    # and Q <= chi2_n, so P(Q > x) <= P(chi2_n > x)
    if chi2.cdf(x, 1) < 1e-17:
        return 1.0
    if chi2.sf(x, len(lam)) == 0.0:
        return 0.0
    mu = lam.sum()
    d = _saddle_d(lam, x)
    a = (1.0 - lam) + lam * d                                  # 1 - 2 lam c, no cancellation
    c = 0.5 * (1.0 - d)
    sig = 1.0 / np.sqrt(np.sum(2.0 * lam * lam / (a * a)))     # 1 / sqrt(K''(c))
    if abs(c) < sig:
        # Pole of 1/s at 0 too close to the saddle point: cross the real axis further out
        c = min(sig, 0.25) if x > mu else -sig
        a = 1.0 - 2.0 * lam * c
        sig = 1.0 / np.sqrt(np.sum(2.0 * lam * lam / (a * a)))
    # Curvature: the parabola adds at most exp(-gamma u^2) to the decay in u = tau / sig
    alpha = gamma / (sig * max(1.0, x * sig))
    log_base = -0.5 * np.sum(np.log(a)) - c * x
    ratio = lam / a
    total, f0, lo = 0.0, None, 0
    while lo * h < max_u:
        u = h * np.arange(lo, lo + 64)
        tau = sig * u
        ds = alpha * tau * tau + 1j * tau                      # s - c
        lk = -0.5 * np.sum(np.log1p(-2.0 * ds[None, :] * ratio[:, None]), axis=0) - ds * x
        f = np.imag(np.exp(lk) * (2.0 * alpha * tau + 1j) / (c + ds))
        if lo == 0:
            f0 = abs(f[0])
            f[0] *= 0.5
        total += f.sum()
        lo += 64
        if np.max(np.abs(f[-8:])) < tol * f0:
            break
    val = total * h * sig / np.pi
    p = 1.0 + np.exp(log_base) * val if c < 0 else np.exp(log_base) * val
    # Rounding may leave p a hair outside [0, 1]; anything else is a failed inversion
    if not np.isfinite(p) or p < -1e-12 or p > 1 + 1e-12:
        raise FloatingPointError(f"numerical inversion failed (x = {x * lmax:.6g}, p = {p})")
    return float(min(1.0, max(0.0, p)))


def fastbat_stat(x, chisq, setpos, r2_cut, lam_all=None):
    """fastBAT on one set. lam_all: eigenvalues of the unpruned LD, reused when nothing
    is pruned. Returns (chisq_obs, p)."""
    keep = fastbat_prune(x, setpos, r2_cut)
    stat = float(np.sum(chisq[keep]))
    if keep.all() and lam_all is not None:
        lam = lam_all
    else:
        xk = x[keep]
        gram = xk @ xk.T if len(xk) <= xk.shape[1] else xk.T @ xk
        lam = scipy.linalg.eigvalsh(gram, driver="evr")
    lam = lam[lam > EIG_TOL]
    return stat, wchisq_sf(lam, stat)


# --------------------------------------------------------------------------- ACAT

def _cot_pi(p, scale=1.0):
    """scale * tan((0.5 - p) * pi) = scale * cot(pi * p), without the cancellation of
    0.5 - p. For p < 1e-15 cot(pi p) = 1 / (pi p) to double precision; scale keeps that
    finite for p down to the smallest subnormal."""
    p = np.asarray(p, dtype=float)
    out = np.empty_like(p)
    tiny, lo = p < 1e-15, (p >= 1e-15) & (p < 0.5)
    hi = p >= 0.5
    out[tiny] = (scale / p[tiny]) / np.pi
    out[lo] = scale / np.tan(np.pi * p[lo])
    out[hi] = -scale / np.tan(np.pi * (1.0 - p[hi]))
    return out


def acat(pvals, weights=None):
    """ACAT: Cauchy combination, P = upper tail of Cauchy at T = sum w_i tan((0.5 - p_i) pi).
    Computed without the 1 - pcauchy() cancellation, so P stays exact below 1e-15.
    NaN p are ignored; p == 0 gives 0; p == 1 is taken as 1 - 1e-16 (as GCTA)."""
    p = np.asarray(pvals, dtype=float)
    w = np.full(len(p), 1.0) if weights is None else np.asarray(weights, dtype=float)
    ok = ~np.isnan(p)
    p, w = p[ok], w[ok]
    if len(p) == 0:
        return float("nan")
    if np.any((p < 0) | (p > 1)):
        raise ValueError("p values must lie in [0, 1]")
    if np.any(p == 0):
        return 0.0
    w = w / w.sum()
    p = np.where(p == 1, 1 - 1e-16, p)
    pmin = p.min()
    if pmin < 1e-300:
        # 1 / tan(pi p) would overflow: scale T by pmin, upper tail is then 1 / (pi T)
        s = float(np.sum(w * _cot_pi(p, scale=pmin)))
        return float(pmin / (np.pi * s))
    t = float(np.sum(w * _cot_pi(p)))
    if t > 0:
        # upper Cauchy tail 0.5 - atan(t)/pi == atan(1/t)/pi, which keeps its precision
        return float(np.arctan(1.0 / t) / np.pi)
    return float(0.5 + np.arctan(-t) / np.pi)


# --------------------------------------------------------------------------- alignment

def palindromic(a1, a2):
    """A/T or C/G SNP: the other strand has the same allele pair, so the strand of the
    GWAS (and the sign of its effect) cannot be told from the alleles"""
    pair = np.char.add(np.asarray(a1, dtype=str), np.asarray(a2, dtype=str))
    return np.isin(pair, ["AT", "TA", "CG", "GC"])


def ambiguous(g_a1, g_a2, g_freq, p_freq, max_maf=AMBIGUOUS_MAF):
    """Palindromic SNPs whose GWAS or panel minor allele frequency is above max_maf: near
    0.5 the frequency check cannot detect a GWAS on the other strand"""
    with np.errstate(invalid="ignore"):
        maf = lambda f: np.minimum(f, 1.0 - f)
        near = (maf(np.asarray(p_freq, dtype=float)) > max_maf) | (maf(np.asarray(g_freq, dtype=float)) > max_maf)
    return palindromic(g_a1, g_a2) & near


def align_alleles(g_a1, g_a2, g_freq, p_a1, p_a2, p_freq, max_diff=MAX_FREQ_DIFF):
    """Align GWAS alleles to the panel (.bim A1 = column 5). Returns (sign, keep, filled):
    sign +1 if GWAS A1/A2 equal bim A1/A2, -1 if swapped (beta flips, freq -> 1 - freq);
    keep is False for allele mismatches and for |aligned freq - panel A1 freq| > max_diff.
    A missing GWAS frequency is taken from the panel (filled), so it never fails the check."""
    g_a1, g_a2, p_a1, p_a2 = (np.asarray(x, dtype=object) for x in (g_a1, g_a2, p_a1, p_a2))
    same = (g_a1 == p_a1) & (g_a2 == p_a2)
    swap = (g_a1 == p_a2) & (g_a2 == p_a1) & ~same
    sign = np.where(same, 1.0, np.where(swap, -1.0, 0.0))
    g_freq = np.asarray(g_freq, dtype=float)
    p_freq = np.asarray(p_freq, dtype=float)
    filled = np.isnan(g_freq) & (same | swap) & ~np.isnan(p_freq)
    freq = np.where(swap, 1.0 - g_freq, g_freq)
    freq = np.where(filled, p_freq, freq)
    with np.errstate(invalid="ignore"):
        close = np.abs(freq - p_freq) <= max_diff
    return sign, (same | swap) & close, filled


def standardise(geno):
    """Rows = SNPs. Centred and scaled to unit norm, so X X' is the correlation matrix."""
    x = geno - geno.mean(axis=1, keepdims=True)
    return x / np.sqrt(np.einsum("ij,ij->i", x, x))[:, None]


def ld_eigen(x):
    """Eigenpairs of R = X X' (x from standardise(), SNPs x samples).
    n <= N: dense eigh of R. n > N: R has rank <= N, so the thin SVD of X gives its
    non-zero eigenpairs without the n x n matrix; dgesdd sometimes does not converge,
    then dgesvd, then the N x N Gram matrix."""
    n, n_samples = x.shape
    if n <= n_samples:
        return scipy.linalg.eigh(x @ x.T, driver="evr")
    for drv in ("gesdd", "gesvd"):
        try:
            u, s, _ = scipy.linalg.svd(x, full_matrices=False, lapack_driver=drv,
                                       check_finite=False)
            return s * s, u
        except np.linalg.LinAlgError:
            log(f"SVD ({drv}) did not converge for a set of {n} SNPs"
                + ("; trying gesvd" if drv == "gesdd" else "; using the Gram-matrix eigen path"))
    lam, w = scipy.linalg.eigh(x.T @ x, driver="evr")
    keep = lam > EIG_TOL
    lam, w = lam[keep], w[:, keep]
    return lam, (x @ w) / np.sqrt(lam)


# --------------------------------------------------------------------------- PLINK .bed

# 2-bit genotype codes, lowest bits = first sample: 00 hom A1, 01 missing, 10 het, 11 hom A2
_A1_COUNT = np.array([2.0, np.nan, 1.0, 0.0])
_DECODE = _A1_COUNT[(np.arange(256)[:, None] >> (2 * np.arange(4))) & 3]          # 256 x 4


class Bed:
    """SNP-major PLINK .bed, read with pread (no mmap: forked workers would each count
    the touched file pages in their RSS)."""

    def __init__(self, path, n_samples, n_snps):
        self.fd = os.open(path, os.O_RDONLY)
        self.n = n_samples
        self.nb = (n_samples + 3) // 4
        magic = os.pread(self.fd, 3, 0)
        if magic != b"\x6c\x1b\x01":
            raise SystemExit(f"{path}: not a SNP-major PLINK .bed")
        size = os.fstat(self.fd).st_size
        if size != 3 + self.nb * n_snps:
            raise SystemExit(f"{path}: size {size} does not fit {n_snps} SNPs x {n_samples} samples")

    def raw(self, idx):
        """Packed bytes of the SNPs idx (sorted), reading runs of nearby SNPs at once."""
        out = np.empty((len(idx), self.nb), dtype=np.uint8)
        if not len(idx):
            return out
        breaks = np.flatnonzero(np.diff(idx) > 64) + 1
        for run in np.split(np.arange(len(idx)), breaks):
            lo, hi = idx[run[0]], idx[run[-1]] + 1
            buf = os.pread(self.fd, (hi - lo) * self.nb, 3 + lo * self.nb)
            block = np.frombuffer(buf, dtype=np.uint8).reshape(hi - lo, self.nb)
            out[run] = block[idx[run] - lo]
        return out

    def genotypes(self, idx):
        """A1 allele counts, SNPs x samples (float64, NaN = missing)."""
        return _DECODE[self.raw(idx)].reshape(len(idx), -1)[:, :self.n]

    def snp_stats(self, idx, chunk=200_000):
        """Per SNP of idx (sorted panel rows): A1 frequency, any missing, polymorphic
        (>= 2 distinct genotypes). Counts the 2-bit codes with popcounts."""
        valid = np.full(self.nb, 0xFF, dtype=np.uint8)
        r = self.n - 4 * (self.nb - 1)                     # samples in the last byte
        valid[-1] = (1 << (2 * r)) - 1                     # padding bits are not samples
        m = len(idx)
        freq = np.empty(m)
        missing = np.empty(m, dtype=bool)
        poly = np.empty(m, dtype=bool)
        count = lambda v: np.bitwise_count(v).sum(axis=1, dtype=np.int64)
        for lo in range(0, m, chunk):
            hi = min(m, lo + chunk)
            b = self.raw(idx[lo:hi]) & valid
            low, high = b & 0x55, (b >> 1) & 0x55
            hom2, miss, het = count(low & high), count(low & ~high), count(high & ~low)
            hom1 = self.n - hom2 - miss - het
            with np.errstate(invalid="ignore", divide="ignore"):
                freq[lo:hi] = (2 * hom1 + het) / (2.0 * (self.n - miss))
            missing[lo:hi] = miss > 0
            poly[lo:hi] = ((hom1 > 0).astype(int) + (het > 0) + (hom2 > 0)) >= 2
        return freq, missing, poly


# --------------------------------------------------------------------------- worker state
# Set in the parent before the fork; the workers only read numpy arrays (no Python
# objects), so copy-on-write leaves them shared.
S = {}


def score_gene(gi):
    """Score set gi. Returns a tuple of numbers, or None (logged) on failure."""
    loc = S["indices"][S["indptr"][gi]:S["indptr"][gi + 1]]    # local rows, set order
    try:
        srt = np.argsort(loc, kind="stable")
        loc = loc[srt]                                          # panel order
        x = standardise(S["bed"].genotypes(S["rows"][loc]))
        lam, vec = ld_eigen(x)
        z = S["z"][loc]
        k, stat, p_mbat = mbat_stat(lam, vec, z, S["prop"])
        fb_stat, p_fb = fastbat_stat(x, z * z, srt, S["r2"], lam_all=lam)
        if not np.all(np.isfinite([stat, p_mbat, fb_stat, p_fb])):
            raise FloatingPointError(f"non-finite result (Chisq_mBAT {stat}, P_mBAT {p_mbat}, "
                                     f"Chisq_fastBAT {fb_stat}, P_fastBAT {p_fb})")
        p = S["p"][loc]
        top = int(np.flatnonzero(p == p.min())[0])              # ties: first in panel order
        n_ties = int(np.sum(p == p[top]))
        rank = S["rank"][loc]
        return (gi, len(loc), int(loc[np.argmin(rank)]), int(loc[np.argmax(rank)]),
                int(loc[top]), n_ties, k, stat, p_mbat, fb_stat, p_fb)
    except Exception as e:  # one bad gene must not stop the others; main() counts them
        log(f"Gene {S['genes'][gi]}: {type(e).__name__}: {e}")
        return (gi, len(loc), f"{type(e).__name__}: {e}")


# --------------------------------------------------------------------------- inputs

def parse_annot(path):
    """gene <tab> chr:start:end <tab> snp1 <tab> snp2 ...; a gene listed twice keeps its
    last line (and the position of that line)."""
    sets = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            snps = [s for s in f[2:] if s]
            if len(f) < 3 or not snps:
                continue
            sets.pop(f[0], None)
            sets[f[0]] = snps
    return sets


def sep_of(path):
    """Tab if the first line has one (fast C parser), else any whitespace."""
    with open(path) as fh:
        return "\t" if "\t" in fh.readline() else r"\s+"


def read_inputs(bfile, ma_path):
    """Panel SNPs that are in the GWAS, with their GWAS row. .ma columns by position
    (SNP A1 A2 freq b se p N, as GCTA reads them); the first of a duplicated id wins in
    both files. Returns (bim table with column 'row' = panel row, GWAS table in the same
    order, number of panel variants)."""
    bim = pd.read_csv(f"{bfile}.bim", sep=sep_of(f"{bfile}.bim"), header=None,
                      usecols=[0, 1, 3, 4, 5], names=["chr", "snp", "pos", "A1", "A2"],
                      dtype={"chr": str, "snp": str, "A1": str, "A2": str},
                      keep_default_na=False, engine="c")
    n_variants = len(bim)
    bim["row"] = np.arange(n_variants)
    dup = bim.snp.duplicated(keep=False)
    sep = sep_of(ma_path)
    head = pd.read_csv(ma_path, sep=sep, nrows=0).columns
    ma = pd.read_csv(ma_path, sep=sep, usecols=list(head[:7]),
                     dtype={c: str for c in head[:3]})[list(head[:7])]
    ma.columns = ["snp", "A1", "A2", "freq", "beta", "se", "p"]
    ma = ma.drop_duplicates("snp", keep="first")
    if dup.any():
        # Which genotype row a duplicated id means is unknowable; stop if the GWAS uses one
        used = bim.snp[dup & bim.snp.isin(ma.snp)].unique()
        if len(used):
            raise SystemExit(f"ERROR: {bfile}.bim: {len(used)} SNP ids of the GWAS occur more than once "
                             f"in the panel (e.g. {', '.join(used[:5])}); give every variant its own "
                             f"id, e.g. with plink --set-all-var-ids.")
        log(f"Panel: {int(dup.sum())} rows with a duplicated SNP id, none of them in the GWAS")
        bim = bim[~bim.snp.duplicated(keep="first")]
    row = pd.Index(ma.snp).get_indexer(bim.snp)
    bim = bim[row >= 0].reset_index(drop=True)
    ma = ma.iloc[row[row >= 0]].reset_index(drop=True).drop(columns="snp")
    for c in ("freq", "beta", "se", "p"):
        ma[c] = pd.to_numeric(ma[c], errors="coerce")
    return bim, ma, n_variants


def fmt(v):
    """Like R data.table::fwrite: 15 significant digits."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NA"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{v:.15g}"


def main():
    global TIE_TOL
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ma", required=True, help="GWAS in GCTA .ma format (SNP A1 A2 freq b se p N); freq may be NA.")
    ap.add_argument("--annot", required=True, help="Pipeline .annot SNP sets.")
    ap.add_argument("--bfile", required=True, help="Reference PLINK prefix (.bed/.bim/.fam), full panel or a subset.")
    ap.add_argument("--annotation", required=True,
                    help="Gene annotation TSV (gene chr start end strand symbol).")
    ap.add_argument("--prop", type=float, default=0.9,
                    help="Share of the LD eigenvalue sum the mBAT eigenvectors explain [0.9].")
    ap.add_argument("--fastbat-r2", type=float, default=0.9,
                    help="fastBAT LD pruning: of a pair with r^2 above this one SNP is dropped [0.9, as GCTA].")
    ap.add_argument("--eigen-tie-tol", type=float, default=TIE_TOL,
                    help="mBAT cut: eigenvalues within this share of the largest count as tied "
                         "with the last one kept and are kept too; 0 = only exactly equal ones [1e-9].")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=1, help="Genes scored in parallel by forked workers [1].")
    ap.add_argument("--ambiguous-maf", type=float, default=AMBIGUOUS_MAF,
                    help="Drop palindromic (A/T, C/G) SNPs whose GWAS or panel MAF is above this: "
                         "their strand cannot be resolved; 0.5 keeps all, 0 drops all [0.4].")
    ap.add_argument("--max-failed-fraction", type=float, default=MAX_FAILED_FRACTION,
                    help="Stop (exit 1) when more than this share of the scorable genes fails "
                         "with an error [0.01]; failed genes are listed in <out>.gene_status.tsv.")
    ap.add_argument("--bed-allele", choices=["A1", "A2"], default="A1",
                    help="Which .bim allele the .bed genotypes count; PLINK 1 .bed counts A1 (column 5) [A1].")
    args = ap.parse_args()
    if not 0 < args.prop <= 1:
        raise SystemExit("--prop must be in (0, 1]")
    if not 0 < args.fastbat_r2 <= 1:
        raise SystemExit("--fastbat-r2 must be in (0, 1]")
    if args.eigen_tie_tol < 0:
        raise SystemExit("--eigen-tie-tol must be >= 0")
    if not 0 <= args.ambiguous_maf <= 0.5:
        raise SystemExit("--ambiguous-maf must be in [0, 0.5]")
    if not 0 <= args.max_failed_fraction <= 1:
        raise SystemExit("--max-failed-fraction must be in [0, 1]")
    TIE_TOL = args.eigen_tie_tol                                # read by n_eigen in the workers
    t0 = time.time()

    bim, g, n_variants = read_inputs(args.bfile, args.ma)
    n_samples = sum(1 for _ in open(f"{args.bfile}.fam"))
    bed = Bed(f"{args.bfile}.bed", n_samples, n_variants)
    log(f"Panel: {n_variants} SNPs x {n_samples} samples, {len(bim)} of them in the GWAS "
        f"[{time.time() - t0:.0f} s]")

    ga = pd.read_csv(args.annotation, sep="\t", header=None, usecols=[0, 1, 2, 3],
                     names=["gene", "chr", "start", "end"], dtype={"gene": str, "chr": str})
    ga = ga.drop_duplicates("gene", keep="first").set_index("gene")

    # (gene, SNP) pairs -> rows of bim (panel SNPs in the GWAS) in set order, repeats once
    sets = parse_annot(args.annot)
    lookup = pd.Index(bim.snp)
    genes, sizes, chunks, not_in_annotation = [], [], [], 0
    status = []                                                 # (gene, status, SNPs, reason) of unscored genes
    for gene, snps in sets.items():
        loc = lookup.get_indexer(snps)
        loc = pd.unique(loc[loc >= 0])
        if not len(loc):
            status.append((gene, "skipped", len(snps), "no SNP of the set in GWAS and panel"))
            continue
        if gene not in ga.index:
            not_in_annotation += 1
            status.append((gene, "skipped", len(loc), f"not in {os.path.basename(args.annotation)}"))
            continue
        genes.append(gene)
        chunks.append(loc.astype(np.int64))
        sizes.append(len(loc))
    del sets, lookup
    if not_in_annotation:
        log(f"Skipping {not_in_annotation} genes with SNPs that are not in {args.annotation}")
    indices = np.concatenate(chunks) if chunks else np.empty(0, dtype=np.int64)
    del chunks

    # Only the SNPs of the sets from here on: local index = rank among them (panel order)
    needed, indices = np.unique(indices, return_inverse=True)
    bim = bim.iloc[needed].reset_index(drop=True)
    g = g.iloc[needed].reset_index(drop=True)
    rows = bim.row.to_numpy(np.int64)
    freq, missing, poly = bed.snp_stats(rows)
    panel_freq = freq if args.bed_allele == "A1" else 1.0 - freq
    sign, aligned, filled = align_alleles(g.A1.to_numpy(), g.A2.to_numpy(), g.freq.to_numpy(),
                                          bim.A1.to_numpy(), bim.A2.to_numpy(), panel_freq)
    # Usable in every set: alleles aligned, frequency close to the panel's, strand resolvable,
    # finite z, and in the LD step neither missing genotypes nor monomorphic
    amb = ambiguous(g.A1.to_numpy(), g.A2.to_numpy(), g.freq.to_numpy(float), panel_freq,
                    args.ambiguous_maf) & aligned
    with np.errstate(divide="ignore", invalid="ignore"):
        z_all = sign * g.beta.to_numpy(float) / g.se.to_numpy(float)
        p_all = g.p.to_numpy(float)
    bad_value = ~np.isfinite(z_all) | ~np.isfinite(p_all) | (p_all < 0) | (p_all > 1)
    usable = aligned & ~amb & ~bad_value & ~missing & poly
    z = np.where(usable, z_all, np.nan)
    pval = np.where(usable, p_all, np.nan)
    log(f"{len(rows)} SNPs in the sets, {int(usable.sum())} usable: "
        f"{int(np.sum(sign == 0))} allele mismatches, "
        f"{int(np.sum((sign != 0) & ~aligned))} with |GWAS - panel frequency| > {MAX_FREQ_DIFF}, "
        f"{int(amb.sum())} palindromic with MAF > {args.ambiguous_maf}, "
        f"{int((aligned & ~amb & bad_value).sum())} with a non-finite z or p outside [0, 1], "
        f"{int((aligned & ~amb & ~bad_value & missing).sum())} with missing genotypes, "
        f"{int((aligned & ~amb & ~bad_value & ~missing & ~poly).sum())} monomorphic dropped; "
        f"{int(filled.sum())} missing GWAS frequencies taken from the panel [{time.time() - t0:.0f} s]")
    del g, freq, panel_freq, sign, aligned, amb, z_all, p_all, bad_value

    # SNP_start / SNP_end: the set's SNPs with the smallest / largest base-pair position,
    # regardless of chromosome (as the R driver wrote it), ties broken by id
    names = bim.snp.to_numpy(dtype=object)
    m = len(names)
    id_rank = np.empty(m, dtype=np.int64)
    id_rank[np.argsort(names, kind="stable")] = np.arange(m)
    rank = np.empty(m, dtype=np.int64)
    rank[np.lexsort((id_rank, bim.pos.to_numpy()))] = np.arange(m)
    del id_rank, bim

    # Drop unusable SNPs from the sets, then sets left empty
    keep = usable[indices]
    seg = np.repeat(np.arange(len(genes)), sizes)
    sizes = np.bincount(seg[keep], minlength=len(genes))
    indices = indices[keep]
    no_usable = [gene for gene, k in zip(genes, sizes) if k == 0]
    status += [(gene, "skipped", n, "no usable SNP (allele / frequency / strand / genotype checks)")
               for gene, n, k in zip(genes, np.bincount(seg, minlength=len(genes)), sizes) if k == 0]
    if no_usable:
        log(f"Skipping {len(no_usable)} genes without a usable SNP (all fail the allele / "
            f"frequency / genotype checks): " + ", ".join(no_usable[:10])
            + (" ..." if len(no_usable) > 10 else ""))
    indptr = np.concatenate([[0], np.cumsum(sizes)])
    log(f"Scoring {int(np.sum(sizes > 0))} genes over {len(indices)} SNP-gene pairs with "
        f"{args.threads} worker(s) [{time.time() - t0:.0f} s]")

    S.update(indices=indices, indptr=indptr, bed=bed, rows=rows, z=z, p=pval,
             rank=rank, prop=args.prop, r2=args.fastbat_r2, genes=genes)
    # Largest sets first: they dominate the run time and would otherwise finish last
    order = [gi for gi in np.argsort(-sizes, kind="stable").tolist() if sizes[gi] > 0]
    results, failures = {}, {}
    if args.threads <= 1 or len(genes) < 2:
        scored = map(score_gene, order)
    else:
        pool = mp.get_context("fork").Pool(args.threads)
        scored = pool.imap_unordered(score_gene, order, chunksize=1)
    for r in scored:
        (failures if len(r) == 3 else results)[r[0]] = r
    if args.threads > 1 and len(genes) >= 2:
        pool.close()
        pool.join()
    status += [(genes[gi], "failed", n, reason) for gi, (_, n, reason) in sorted(failures.items())]

    n_ties = 0
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for gi, gene in enumerate(genes):
            if gi not in results:
                continue
            _, n, i_start, i_end, i_top, ties, k, stat, p_mbat, fb_stat, p_fb = results[gi]
            n_ties += ties > 1
            a = ga.loc[gene]
            chrom = int(a.chr) if str(a.chr).isdigit() else a.chr
            vals = [gene, chrom, int(a.start), int(a.end), n, names[i_start], names[i_end],
                    names[i_top], float(pval[i_top]), k, stat, acat([p_fb, p_mbat]), p_mbat,
                    fb_stat, p_fb]
            out.write("\t".join(v if isinstance(v, str) else fmt(v) for v in vals) + "\n")
    status_path = re.sub(r"\.gene\.assoc\.mbat$", "", args.out) + ".gene_status.tsv"
    pd.DataFrame(status, columns=["Gene", "Status", "No.SNPs", "Reason"]).to_csv(
        status_path, sep="\t", index=False)
    failed = len(failures)
    n_scorable = len(results) + failed
    log(f"Wrote {len(results)} gene results to {args.out} ({failed} failed, "
        f"{len(status) - failed} skipped, listed in {status_path}; "
        f"{n_ties} with a tied top SNP, first in panel order kept) [{time.time() - t0:.0f} s]")
    if not results:
        raise SystemExit(f"ERROR: no gene of {args.annot} could be scored")
    if failed > args.max_failed_fraction * n_scorable:
        raise SystemExit(f"ERROR: {failed} of {n_scorable} genes ({100 * failed / n_scorable:.2f}%) failed "
                         f"with an error, more than the allowed {100 * args.max_failed_fraction:g}% "
                         f"(mbat_max_failed_fraction); reasons in {status_path}")


if __name__ == "__main__":
    main()
