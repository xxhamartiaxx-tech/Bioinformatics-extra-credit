#!/usr/bin/env python3
"""A PAM mutation model built from the PAM250 scoring matrix file.

The original Dayhoff PAM1 probability matrix is not among our data files, only the
PAM250 *log-odds scores*.  We turn them back into probabilities in three steps:

 1. A score is  S(a,b) = (1/scale) * ln( q(a,b) / (p(a) p(b)) ),  with scale = ln(2)/3
    (written in the file header).  So  q(a,b) = p(a) p(b) exp(scale * S(a,b)):
    the probability of seeing a and b aligned at 250 PAM distance.
 2. The 250-PAM transition matrix is  M250[a][b] = q(a,b) / sum_b q(a,b).
 3. The one-step matrix is a fractional power of it:  M(t) = M250 ** t.  M250 is
    "reversible", which makes it a symmetric matrix in disguise, so the power can be
    computed from an eigen-decomposition.  We choose t so that on average exactly 1 %
    of the residues change in one step - that is the definition of 1 PAM.

p(a) are the Dayhoff (1978) amino-acid frequencies.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_matrix, find_matrix, AMINO  # noqa: E402

DAYHOFF_FREQ = dict(A=.087, R=.041, N=.040, D=.047, C=.033, Q=.038, E=.050, G=.089, H=.034, I=.037,
                    L=.085, K=.081, M=.015, F=.040, P=.051, S=.070, T=.058, W=.010, Y=.030, V=.065)


class PamModel:
    """Protein evolution model: a PAM1 mutation matrix reconstructed from the PAM250 scores.
    power(t) gives the t-step matrix, pam(k) the k-PAM matrix."""
    def __init__(self, matrix_name="PAM250", scale=math.log(2) / 3):
        S = read_matrix(find_matrix(matrix_name))
        p = np.array([DAYHOFF_FREQ[a] for a in AMINO])
        p = p / p.sum()
        n = len(AMINO)
        q = np.zeros((n, n))
        for i, a in enumerate(AMINO):
            for j, b in enumerate(AMINO):
                q[i, j] = p[i] * p[j] * math.exp(scale * S[(a, b)])
        q = q / q.sum()                      # the integer scores are rounded: renormalize
        self.freq = q.sum(axis=1)            # stationary distribution implied by q
        self.m250 = q / self.freq[:, None]   # rows sum to 1
        # symmetric form  A = D^1/2 M D^-1/2  -> real eigenvalues
        d = np.sqrt(self.freq)
        sym = (d[:, None] * self.m250) / d[None, :]
        sym = (sym + sym.T) / 2
        self.eigval, self.eigvec = np.linalg.eigh(sym)
        self.eigval = np.clip(self.eigval, 1e-9, None)   # rounding can give tiny negatives
        self._d = d
        # find the power t giving 1 % expected change (bisection)
        lo, hi = 1e-6, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if self.change_fraction(self.power(mid)) < 0.01:
                lo = mid
            else:
                hi = mid
        self.t1 = (lo + hi) / 2
        self.pam1 = self.power(self.t1)

    def power(self, t):
        """M250 ** t as a 20x20 row-stochastic matrix."""
        mt = (self.eigvec * self.eigval ** t) @ self.eigvec.T
        m = (mt * self._d[None, :]) / self._d[:, None]
        m = np.clip(m, 0, None)               # tiny negative entries are rounding noise
        return m / m.sum(axis=1, keepdims=True)

    def change_fraction(self, m):
        """Expected fraction of residues that differ after applying matrix m."""
        return float(np.sum(self.freq * (1 - np.diag(m))))

    def pam(self, k):
        """Transition matrix after k PAM units = PAM1 applied k times (k a whole number).
        This is exactly what the simulator does, step by step."""
        return np.linalg.matrix_power(self.pam1, int(k))

    def step_tables(self):
        """For fast simulation: per residue the probability of changing in one step
        and the cumulative distribution of the new residue given that it changes."""
        change = {}
        cum = {}
        for i, a in enumerate(AMINO):
            row = self.pam1[i].copy()
            row[i] = 0.0
            c = row.sum()
            change[a] = c
            run, cs = 0.0, []
            for x in row / c:
                run += x
                cs.append(run)
            cum[a] = cs
        return change, cum


if __name__ == "__main__":
    m = PamModel()
    print("power t of PAM250 that is 1 PAM: %.5f (1/250 = %.5f)" % (m.t1, 1 / 250))
    print("negative eigenvalues clipped:", int((np.linalg.eigvalsh((m.freq[:, None] ** 0.5 * m.m250) / m.freq[None, :] ** 0.5) < 0).sum()))
    print("%6s %18s" % ("PAM", "expected identity"))
    for k in (1, 10, 30, 50, 80, 100, 160, 200, 250, 300):
        mk = m.pam(k)
        print("%6d %17.1f%%" % (k, 100 * (1 - m.change_fraction(mk))))
    print("rows of PAM1 sum to 1:", bool(np.allclose(m.pam1.sum(axis=1), 1)),
          " all entries >= 0:", bool((m.pam1 >= -1e-12).all()))
