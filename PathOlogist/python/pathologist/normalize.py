"""Raw counts -> normalized, approximately normal expression matrix.

normalize_counts() does the three steps for all genes; the pathway analysis works with
this matrix:
  1. library size:   sum of counts per sample;
  2. normalization:  TMM scaling factors (Robinson & Oshlack 2010), as
                     edgeR::calcNormFactors(method = "TMM");
  3. transformation: log2((count + 0.5) / (library size * factor + 1) * 1e6),
                     as limma::voom (Law et al. 2014).

Zero rule: a count of 0 is 0 in the expression matrix and stays 0 in every
later step.  log2-CPM is negative for low counts, so 0 would lie above genes
that are expressed at a low level.  One constant ("offset") is therefore added
to all non-zero values: the depth of the deepest library, so that a zero count
there is exactly 0.  Every non-zero count is then above 1.5, and differences
between samples, variances and the shape of the distribution are unchanged.
logcpm holds the values without the offset, identical to limma.

The gene analysis works with fewer genes. Between steps 2 and 3 the genes with no or low
expression are left out:
  normalized_counts(): count / effective library size x common library size (the geometric
                       mean of the effective library sizes, as in edgeR). These are
                       counts, not CPM, TPM or RPKM;
  gene_filter():       a gene is low in a sample if its normalized count is below 10. It
                       is left out if it is low in as many samples as the smallest
                       condition has.
Step 3 is then done for the genes that are left. log2((count + 0.5) / (effective size + 1)
x 1e6) is the log2 of the normalized count apart from the two small constants of voom and
a factor that is the same for all samples.
"""

from dataclasses import dataclass

import numpy as np
from scipy.stats import rankdata


@dataclass
class Normalized:
    expression: np.ndarray  # genes x samples; 0 where the count is 0
    logcpm: np.ndarray  # limma::voom()$E
    zero: np.ndarray  # True where the count is 0
    library: np.ndarray  # sum of counts per sample
    factors: np.ndarray  # TMM factor per sample
    offset: float

    @property
    def effective(self):
        return self.library * self.factors

    def take(self, rows):
        """The same samples, fewer genes. Library sizes and TMM factors are those of all genes."""
        return Normalized(
            self.expression[rows],
            self.logcpm[rows],
            self.zero[rows],
            self.library,
            self.factors,
            self.offset,
        )


@dataclass
class Genes:
    """The genes of the gene analysis: those that passed the filter."""

    rows: np.ndarray  # positions in the count matrix
    norm: Normalized  # normalized and transformed values of these genes
    low: float  # a normalized count below this is low
    size: int  # left out if low in this many samples
    rule: str  # where the size comes from: SIZE_RULES


SIZE_RULES = {
    'condition': 'smallest condition',
    'number': 'number given',
    'all': 'all samples (no condition chosen)',
}


def check_counts(Y, cols):
    """Refuse input that cannot be raw counts; return a list of remarks."""
    Y = np.asarray(Y, float)
    note = []
    if np.isnan(Y).any():
        raise ValueError(
            f'{int(np.isnan(Y).sum()):,} cells are empty or not numeric. Raw counts need a number'
            ' in every cell (0 if no read was found).'
        )
    if not np.isfinite(Y).all() or (Y < 0).any():
        raise ValueError('Negative or infinite values found: these are not raw counts.')
    lib = Y.sum(0)
    d = sorted({c for c in cols if list(cols).count(c) > 1})
    if d:
        raise ValueError('Sample names must be unique. Repeated: ' + ', '.join(d[:5]))
    if (lib == 0).any():
        raise ValueError(
            'No reads at all in: ' + ', '.join(str(c) for c, z in zip(cols, lib == 0) if z)
        )
    if Y.shape[1] < 2:
        raise ValueError('At least two samples are needed.')
    frac = (Y != np.floor(Y)).mean()
    if Y.max() < 50 or (frac > 0 and np.ptp(lib) < 1e-3 * lib.mean()):
        raise ValueError(
            'These values look normalized already (small values, or equal library sizes as in'
            ' CPM/TPM). Raw counts are needed.'
        )
    if frac > 0:
        note.append(
            f'{100 * frac:.1f}% of the values are not whole numbers. Accepted as estimated counts'
            ' (Salmon, RSEM); TPM or FPKM would be wrong here.'
        )
    if lib.min() < 1e6:
        note.append(f'{int((lib < 1e6).sum())} sample(s) have fewer than 1 million reads.')
    if lib.max() > 10 * lib.min():
        note.append(f'Library sizes differ {lib.max() / lib.min():.0f}-fold.')
    if Y.shape[1] < 10:
        note.append(
            f'Only {Y.shape[1]} samples: two states can rarely be separated with fewer than'
            ' about 10.'
        )
    return note


def tmm_factors(counts):
    """TMM scaling factors, as edgeR::calcNormFactors(method='TMM')."""
    Y = np.asarray(counts, float)
    lib = Y.sum(0)
    f = np.ones(Y.shape[1])
    Z = Y[(Y > 0).any(1)]
    f75 = np.quantile(Z / lib, 0.75, axis=0) if len(Z) else np.zeros(Y.shape[1])
    ref = (
        int(np.argmax(np.sqrt(Z).sum(0)))
        if np.median(f75) < 1e-20
        else int(np.argmin(abs(f75 - f75.mean())))
    )
    r = Z[:, ref]
    nR = lib[ref]
    for j in range(Y.shape[1]):
        y = Z[:, j]
        n = lib[j]
        ok = (y > 0) & (r > 0)
        y, rr = y[ok], r[ok]
        M = np.log2((y / n) / (rr / nR))
        # written as in edgeR: ties fall the same way
        A = (np.log2(y / n) + np.log2(rr / nR)) / 2
        if len(M) == 0 or abs(M).max() < 1e-6:
            continue
        m = len(M)
        lo = np.floor(m * 0.3) + 1
        ls = np.floor(m * 0.05) + 1
        rM, rA = rankdata(M), rankdata(A)
        k = (rM >= lo) & (rM <= m + 1 - lo) & (rA >= ls) & (rA <= m + 1 - ls)
        w = 1 / ((n - y) / n / y + (nR - rr) / nR / rr)
        val = (w[k] * M[k]).sum() / w[k].sum()
        f[j] = 2**val if np.isfinite(val) else 1.0
    return f / np.exp(np.log(f).mean())


def voom_transform(counts, effective):
    """limma::voom()$E: log2 counts per million with 0.5 and 1 added."""
    return np.log2((np.asarray(counts, float) + 0.5) / (np.asarray(effective, float) + 1) * 1e6)


def normalize_counts(counts):
    """Library size, TMM and voom transformation of a genes x samples matrix."""
    Y = np.asarray(counts, float)
    lib = Y.sum(0)
    f = tmm_factors(Y)
    eff = lib * f
    L = voom_transform(Y, eff)
    zero = Y == 0
    offset = float(np.log2((eff.max() + 1) / 0.5e6))
    return Normalized(np.where(zero, 0.0, L + offset), L, zero, lib, f, offset)


def normalized_counts(counts, effective):
    """Counts at a common library size (TMM-normalized, not transformed)."""
    n = np.asarray(effective, float)
    return np.asarray(counts, float) / n * np.exp(np.log(n).mean())


def gene_filter(N, size, low=10.0):
    """N: normalized counts, genes x samples. Returns keep (True: the gene stays) and off
    (True where the gene has no or low expression: no read, or a normalized count below
    `low`). A gene is left out if it is low in `size` or more samples."""
    off = (N < low) | (N == 0)
    return off.sum(1) < size, off


def smallest_condition(condition):
    """Samples in the smallest condition. Conditions with a single sample do not count."""
    n = [k for k in np.unique(np.asarray(condition, str), return_counts=True)[1] if k > 1]
    if not n:
        raise ValueError(
            'Every condition has only one sample. Enter the number of samples for the gene filter.'
        )
    return int(min(n))


def write_filter(path, N, off, keep, condition, ids, heads):
    """One line per gene of the count matrix: mean normalized count and samples with no or low
    expression in every condition, and whether the gene stays in the gene analysis. The last
    column names the conditions in which no sample is low."""
    c = np.asarray(condition if len(condition) else ['all_samples'] * N.shape[1], str)
    u = sorted(set(c))
    G = [c == x for x in u]
    M = np.column_stack([N[:, g].mean(1) for g in G])
    K = np.column_stack([off[:, g].sum(1) for g in G])
    with open(path, 'w', encoding='utf-8') as f:
        f.write(
            '\t'.join([
                *heads,
                *(f'Mean_normalized_count_{x}' for x in u),
                *(f'No_or_low_samples_{x}' for x in u),
                'No_or_low_samples',
                'Result',
                'Expressed_in_all_samples_of',
            ])
            + '\n'
        )
        for i, r in enumerate(ids):
            f.write(
                '\t'.join([
                    *r,
                    *('%.6g' % x for x in M[i]),
                    *map(str, K[i]),
                    str(K[i].sum()),
                    'kept' if keep[i] else 'left out',
                    ', '.join(x for x, k in zip(u, K[i]) if k == 0) or '-',
                ])
                + '\n'
            )


def normality(norm, least=10):
    """How close to normal the transformed values are.  Per gene with at least
    `least` non-zero samples: skewness on the log2-CPM scale and on the CPM
    scale, and the pooled standardized values for a Q-Q plot."""
    k = (~norm.zero).sum(1) >= least
    X = np.where(norm.zero, np.nan, norm.logcpm)[k]

    def standard(M):
        with np.errstate(all='ignore'):
            return (M - np.nanmean(M, 1, keepdims=True)) / np.nanstd(M, 1, keepdims=True)

    z, r = standard(X), standard(2.0**X)
    return dict(
        genes=int(k.sum()),
        z=z[np.isfinite(z)],
        raw=r[np.isfinite(r)],
        skew=np.nanmean(z**3, 1),
        skew_raw=np.nanmean(r**3, 1),
    )
