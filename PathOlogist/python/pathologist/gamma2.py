"""One or two gamma distributions per gene, and the up/down probabilities.

Published method (Efroni et al. 2007, PLoS ONE 2:e425; 2008, PLoS ONE 3:e2901):
expression of one gene across samples is a mixture of a "down" and an "up"
gamma distribution, fitted by EM; BIC decides between one and two distributions;
UDP is the posterior probability of the "up" distribution.

Two gamma distributions exist if ALL of these hold; otherwise ONE gamma
distribution is used for all samples of the gene:
  1. BIC: L2 - 5/2 ln(n) > L1 - 2/2 ln(n), the form in which the largest is best;
     AIC: L2 - 5 > L1 - 2 (the script asks for both; AIC matters below 8 samples)
     L1, L2: log-likelihoods with one gamma (2 parameters) and two (5 parameters);
  2. size: each distribution holds at least min_size percent of the samples with reads
     (default 10 %), or min_size samples if size_unit is 'samples', and never fewer than 3.
     If the size is below 3 samples for the whole study, nothing is calculated (warning);
  3. overlap <= max_overlap (default 0.50), with the overlap of the script: the area shared by
     two normal curves that have the two means and the pooled standard deviation,
     2 * Phi(-d / 2), d = |mean1 - mean2| / sqrt((sd1^2 + sd2^2) / 2).  Two
     distributions with the same mean have overlap 1, whatever their widths.
     0.50 means that the two means are at least 1.35 SD apart (0.30: 2.07 SD).
EM runs from several starting splits and the best likelihood is kept.  Beyond
the two means the posterior is held, so a higher expression value can never get
a lower probability of being "up".

One gamma: all samples come from the same distribution, so all get the same
state: "up" (1) if the mean of the gamma, shape x scale, is at or above
single_cutoff (default 1.00 log2-CPM, 2 counts per million), otherwise "down" (0).

Distributions come from scipy.stats.gamma.  SciPy has no gamma-mixture fitter,
so the EM step is here; it was checked against R mixtools::gammamixEM.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.special import digamma, erfc, expit, gammaln, zeta
from scipy.stats import gamma

warnings.filterwarnings('ignore', 'overflow encountered in divide', RuntimeWarning, 'scipy')


FEWEST = 3  # a group of samples cannot be smaller


@dataclass
class Settings:
    max_overlap: float = 0.50
    min_size: float = 10.0  # smallest distribution, in percent or in samples
    size_unit: str = 'percent'  # 'percent' of the non-zero samples of the gene, or 'samples'
    random_starts: int = 4
    single_cutoff: float = 1.0  # one gamma: mean log2-CPM >= cutoff -> "up"; 1 = 2 CPM
    seed: int = 0

    def smallest(self, n):
        """Smallest number of samples per distribution, for a gene with n samples with reads."""
        return max(FEWEST, self.asked(n))

    def asked(self, n):
        """The size limit in samples: the number itself, or the percentage of n."""
        if self.size_unit == 'percent':
            return self.min_size * n / 100
        if self.size_unit == 'samples':
            return self.min_size
        raise ValueError("size_unit must be 'percent' or 'samples'.")

    def size_text(self):
        """The size limit in words: "10% of the samples" or "5 samples"."""
        return f'{self.min_size:g}' + ('% of the samples' if self.size_unit == 'percent' else ' samples')

    def warning(self, n):
        """Why the states cannot be determined in a study of n samples; '' if they can."""
        k = self.asked(n)
        if k < FEWEST - 1e-9:
            if self.size_unit == 'percent':
                size = f'{self.min_size:g}% of {n} samples is {k:.2g}'
                least = 100 * FEWEST / n
                help_ = f'Enter at least {np.ceil(least * 10) / 10:g}%, or {FEWEST} samples.'
            else:
                size, help_ = f'the size is {k:g}', f'Enter at least {FEWEST} samples.'
            if n < 2 * FEWEST:
                help_ = f'At least {2 * FEWEST} samples are needed.'
            return (
                f'Up/down states are not calculated: {size}, and a group needs at least {FEWEST}'
                f' samples. These are too few samples to determine the up and down states. {help_}'
            )
        if 2 * k > n + 1e-9:
            return (
                f'Up/down states are not calculated: two groups of {k:g} samples do not fit into'
                f' {n} samples. Enter a smaller size.'
            )
        return ''


def curves(t, i, x):
    """Weighted down/up densities and UDP curve of gene i, for plotting."""
    a, b, w, y = t['shape'][i], t['scale'][i], t['weight'][i], x + t['shift'][i]
    return (
        w[0] * gamma.pdf(y, a[0], scale=b[0]),
        w[1] * gamma.pdf(y, a[1], scale=b[1]),
        posterior(y[None], a[None], b[None], w[None])[0],
    )


STATUS = {
    0: 'two gammas',
    1: 'one gamma (BIC, AIC)',
    2: 'one gamma (overlap)',
    3: 'one value',
    4: 'missing values',
    5: 'all counts zero',
    6: 'one gamma (few samples)',
}
ONE = (1, 2, 6)  # calls with one gamma distribution for all samples


def _shape(s):
    """Solve log(a) - digamma(a) = s elementwise (gamma maximum likelihood)."""
    s = np.maximum(s, 1e-12)
    a = (3 - s + np.sqrt((s - 3) ** 2 + 24 * s)) / (12 * s)
    for _ in range(4):  # Newton; the start is within 1.5 %
        new = a - (np.log(a) - digamma(a) - s) / (1 / a - zeta(2, a))
        a = np.where(new > 0, new, a / 2)  # zeta(2, a) = trigamma(a)
    return a


def fit_single(X):
    """Maximum-likelihood gamma per row: shape, scale, log-likelihood."""
    m = X.mean(1)
    a = _shape(np.log(m) - np.log(X).mean(1))
    b = m / a
    return a, b, gamma.logpdf(X, a[:, None], scale=b[:, None]).sum(1)


def portable_random(seed, index, n):
    """Uniform numbers from (seed, gene index): Park-Miller generator.

    The same in Python and MATLAB, and independent of how genes are split
    over processor cores.
    """
    M = 2147483647
    z = (int(seed) * 7919 + np.asarray(index, np.int64) * 104729 + 1) % M
    z = np.where(z == 0, 1, z)
    out = []
    for k in range(n + 3):
        z = z * 48271 % M
        out.append(z / M)
    return np.stack(out[3:], 1)


def _starts(X, cfg, index):
    """Boolean 'up' membership, genes x starts x samples."""
    P, n = X.shape
    S = np.sort(X, 1)
    C = np.cumsum(S, 1)[:, :-1]
    k = np.arange(1, n)
    g = C**2 / k + (S.sum(1, keepdims=True) - C) ** 2 / (n - k)
    cut = S[np.arange(P), np.argmax(g, 1)]  # exact 2-means
    cuts = [cut, *(np.quantile(X, q, axis=1) for q in (0.5, 0.25, 0.75))]
    if cfg.random_starts:
        q = 0.08 + 0.84 * portable_random(cfg.seed, index, cfg.random_starts)
        cuts += [
            S[np.arange(P), np.clip((q[:, r] * n).astype(int), 1, n - 2)]
            for r in range(cfg.random_starts)
        ]
    return X[:, None, :] > np.stack(cuts, 1)[:, :, None]


def fit_mixture(X, cfg=Settings(), index=None, tol=1e-7, maxiter=1000):
    """EM for two gammas on every row of X. Returns dict of arrays (component 1 = up)."""
    P, n = X.shape
    index = np.arange(P) if index is None else index
    need = cfg.smallest(n)
    W = _starts(X, cfg, index).astype(float)
    S = W.shape[1]
    Y = np.broadcast_to(X[:, None, :], W.shape).reshape(-1, n)
    W = W.reshape(-1, n)
    LY = np.log(Y)
    N = len(Y)
    a = np.ones((N, 2))
    b = np.ones((N, 2))
    eta = np.full((N, 2), 0.5)
    ll = np.full(N, -np.inf)
    live = np.ones(N, bool)
    bad = np.zeros(N, bool)
    for it in range(maxiter):
        i = np.where(live)[0]
        if len(i) == 0:
            break
        y, ly, w = Y[i], LY[i], W[i]
        for c, r in ((1, w), (0, 1 - w)):  # M-step
            A = r.sum(1)
            m = (r * y).sum(1) / np.maximum(A, 1e-300)
            s = np.log(np.maximum(m, 1e-300)) - (r * ly).sum(1) / np.maximum(A, 1e-300)
            a[i, c] = _shape(s)
            b[i, c] = m / a[i, c]
            eta[i, c] = A / n
            # a state without enough samples
            bad[i[A < need]] = True
        live &= ~bad
        i = np.where(live)[0]
        if len(i) == 0:
            break
        y, ly = (Y[i], LY[i]) if len(i) < len(y) else (y, ly)
        q = np.log(eta[i]) - gammaln(a[i]) - a[i] * np.log(b[i])
        g = a[i] - 1  # E-step, gamma log-density written out
        L0 = ly * g[:, :1]
        L0 -= y / b[i, :1]
        L0 += q[:, :1]
        d = ly * g[:, 1:]
        d -= y / b[i, 1:]
        d += q[:, 1:]
        d -= L0
        W[i] = expit(d)
        new = (L0 + np.logaddexp(0, d)).sum(1)
        conv = abs(new - ll[i]) <= tol * np.maximum(1, abs(new))
        ll[i] = new
        live[i[conv]] = False
    ll[bad] = -np.inf
    ll = ll.reshape(P, S)
    best = ll.argmax(1)
    r = np.arange(P) * S + best
    a, b, eta, ll = a[r], b[r], eta[r], ll[np.arange(P), best]
    flip = a[:, 0] * b[:, 0] > a[:, 1] * b[:, 1]
    for M in (a, b, eta):
        M[flip] = M[flip][:, ::-1]
    return dict(shape=a, scale=b, weight=eta, loglik=ll, best_start=best)


def overlap(a, b):
    """Overlap of the two distributions per row, as in the original script."""
    mu = a * b
    sd = np.sqrt(a) * b
    d = abs(mu[:, 1] - mu[:, 0]) / np.sqrt((sd**2).mean(1))
    return erfc(d / np.sqrt(8))  # 2 * Phi(-d / 2)


def posterior(x, a, b, eta):
    """P(up | x), held constant beyond the two means."""
    mu = a * b
    y = np.clip(x, mu[..., :1], mu[..., 1:])
    L = [
        np.log(eta[..., c : c + 1]) + gamma.logpdf(y, a[..., c : c + 1], scale=b[..., c : c + 1])
        for c in (0, 1)
    ]
    return np.exp(L[1] - np.logaddexp(L[0], L[1]))


def udp_block(X, cfg=Settings(), index=None, offset=0.0):
    """UDP and fit table for a block of rows. offset: constant contained in X
    (see normalize.py); the one-state cut-off refers to X - offset."""
    X = np.asarray(X, float)
    P, n = X.shape
    index = np.arange(P) if index is None else np.asarray(index)
    U = np.full((P, n), np.nan)
    T = dict(
        status=np.full(P, 4),
        overlap=np.full(P, np.nan),
        bic1=np.full(P, np.nan),
        bic2=np.full(P, np.nan),
        shape=np.full((P, 2), np.nan),
        scale=np.full((P, 2), np.nan),
        weight=np.full((P, 2), np.nan),
        shape1=np.full(P, np.nan),  # the single gamma
        scale1=np.full(P, np.nan),
        aic1=np.full(P, np.nan),
        aic2=np.full(P, np.nan),
        shift=np.zeros(P),
    )
    ok = np.isfinite(X).all(1)
    shift = np.where(ok & (np.where(ok, X.min(1), 1) <= 0), 1 - X.min(1), 0.0)
    T['shift'] = np.nan_to_num(shift)
    Z = X + T['shift'][:, None]
    # one gamma: the maximum-likelihood mean, shape x scale, is the mean of the samples
    one = np.where(
        np.where(ok, Z.mean(1) - T['shift'], 0) - offset >= cfg.single_cutoff - 1e-12, 1.0, 0.0
    )
    U[ok] = one[ok][:, None]
    const = ok & (np.ptp(np.where(ok[:, None], Z, 0), 1) <= 1e-9)
    T['status'][const] = 3
    r = np.where(ok & ~const)[0]
    if len(r):
        T['shape1'][r], T['scale1'][r], l1 = fit_single(Z[r])
        T['bic1'][r] = l1 - np.log(n)
        T['aic1'][r] = l1 - 2
    if len(r) and n >= 2 * cfg.smallest(n):
        Y = Z[r]
        T['status'][r] = 1
        m = fit_mixture(Y, cfg, index[r])
        f = np.isfinite(m['loglik'])
        # larger is better, as published
        T['bic2'][r] = m['loglik'] - 2.5 * np.log(n)
        T['aic2'][r] = m['loglik'] - 5
        for k in ('shape', 'scale', 'weight'):
            T[k][r[f]] = m[k][f]
        q = r[f]
        T['overlap'][q] = overlap(T['shape'][q], T['scale'][q])
        two = q[(T['bic2'][q] > T['bic1'][q]) & (T['aic2'][q] > T['aic1'][q])]
        sep = T['overlap'][two] <= cfg.max_overlap
        T['status'][two] = np.where(sep, 0, 2)
        g = two[sep]
        U[g] = posterior(Z[g], T['shape'][g], T['scale'][g], T['weight'][g])
    elif len(r):
        T['status'][r] = 6
    return U, T
