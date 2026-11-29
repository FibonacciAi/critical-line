"""gamma-model optimum for larger h (NOTES §5.4), ASSUMING the structure (S) found exactly in
swin.py for h = 4, 5, 6:
   ker kappa = <e_{2h-2}>  (K_{2h-2} = 0),  A_{-1..2h-1} independent mod span K,
   admissible sum targets = span{K_{2h-3}, K_{2h-1}} (both Phi⊗Id, generic combination invertible).
A piece is a finitely supported gamma (index m = A/B mode index) with jet(gamma) in ker kappa,
jet_j = sum_m gamma_m C(m,j), j < 2h.  Hull I=[b0,a1]: col weights m+1 (m in I, m>=-1), row weights
2h-1-m (m in I, m<=2h-1).  Sum rule: Gamma = sum of pieces has Gamma = 0 on [-1,2h-1] and
jet(Gamma|_{m>=2h}) in span{e_{2h-3},e_{2h-2},e_{2h-1}} with (c_{2h-3},c_{2h-1}) != 0.

Linear algebra is done mod a 31-bit prime p.  Feasibility over Q implies feasibility mod p
(all data are integers), so the optimum computed mod p is a LOWER bound on the true (Q) optimum;
validated against the exact results of swin.py for h = 4, 5, 6.
Cost models:  sqrt : sqrt(min(4h, maxcolweight)) + sqrt(min(4h, maxrowweight)), / (4 sqrt h)
              dims : log2 sum_{col} p(w) + log2 sum_{row} p(w), / (4 log2 p(h))       (uncapped, = paper's count)
              cdims: same with each side capped at 2 log2 p(h)                       (true-rank upper bound)
Usage: python3 swin_model.py h1 h2 ...
"""
import sys
import math
import numpy as np
from math import comb
from count import partition_numbers
from fock import gbinom

PR = 2147483629
PN = partition_numbers(2000)


def nullspace_mod(M, n, p=PR):
    """Right nullspace mod p of M (list of rows, n columns). Returns array (k, n)."""
    if len(M) == 0:
        return np.eye(n, dtype=np.int64)
    A = np.array(M, dtype=np.int64) % p
    rows = A.shape[0]
    piv = []
    r = 0
    for c in range(n):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        pr = r + nz[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - (col[nzr, None] * A[r][None, :]) % p) % p
        piv.append(c)
        r += 1
        if r == rows:
            break
    free = [c for c in range(n) if c not in piv]
    out = np.zeros((len(free), n), dtype=np.int64)
    for k, f in enumerate(free):
        out[k, f] = 1
        for i, pc in enumerate(piv):
            out[k, pc] = (-A[i, f]) % p
    return out


def mm(A, B, p=PR):
    """(A @ B) mod p without int64 overflow."""
    A = np.asarray(A, dtype=np.int64) % p
    B = np.asarray(B, dtype=np.int64) % p
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    for k in range(A.shape[1]):
        out = (out + (A[:, k][:, None] * B[k][None, :]) % p) % p
    return out


def rank_mod(A, p=PR):
    A = np.array(A, dtype=np.int64) % p
    if A.size == 0:
        return 0
    rows, n = A.shape
    r = 0
    for c in range(n):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        pr = r + nz[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - (col[nzr, None] * A[r][None, :]) % p) % p
        r += 1
        if r == rows:
            break
    return r


class Model:
    def __init__(self, h, model):
        self.h, self.H, self.model = h, 2 * h, model
        H = self.H
        self.ms = list(range(-2 * h - 4, 4 * h + 3))
        self.pos = {m: i for i, m in enumerate(self.ms)}
        self.n = len(self.ms)
        # jet matrix mod p: J[j][i] = C(m_i, j)
        self.J = np.array([[gbinom(m, j) % PR for m in self.ms] for j in range(H)], dtype=np.int64)
        self.cons_rows = [j for j in range(H) if j != H - 2]  # jet must lie in <e_{2h-2}>
        self.N = PN[h]

    def cost(self, b0, a1):
        h, H = self.h, self.H
        cw = [m + 1 for m in range(max(b0, -1), a1 + 1)]
        rw = [H - 1 - m for m in range(b0, min(a1, H - 1) + 1)]
        if not cw or not rw:
            return None
        if self.model == 'sqrt':
            return math.sqrt(min(4 * h, max(cw))) + math.sqrt(min(4 * h, max(rw)))
        sc = math.log2(sum(PN[w] for w in cw))
        sr = math.log2(sum(PN[w] for w in rw))
        if self.model == 'cdims':
            cap = 2 * math.log2(self.N)
            sc, sr = min(sc, cap), min(sr, cap)
        return sc + sr

    def norm(self):
        return 4 * math.sqrt(self.h) if self.model == 'sqrt' else 4 * math.log2(self.N)

    def V(self, b0, a1):
        idx = [self.pos[m] for m in range(b0, a1 + 1)]
        M = self.J[self.cons_rows][:, idx]
        ns = nullspace_mod(M.tolist(), len(idx))
        out = np.zeros((ns.shape[0], self.n), dtype=np.int64)
        out[:, idx] = ns
        return out

    def feasible(self, c):
        """Pieces with cost <= c: maximal hulls for each b0."""
        vecs = []
        for b0 in self.ms:
            best = None
            for a1 in range(b0, self.ms[-1] + 1):
                cc = self.cost(b0, a1)
                if cc is None:
                    continue
                if cc <= c + 1e-12:
                    best = a1
            if best is not None:
                v = self.V(b0, best)
                if v.shape[0]:
                    vecs.append(v)
        if not vecs:
            return False
        B = np.vstack(vecs)
        # reduce to a basis
        Bt = nullspace_mod(nullspace_mod(B.tolist(), self.n).tolist(), self.n) if B.shape[0] else B
        H = self.H
        ov = [self.pos[m] for m in range(-1, H)]
        R = [self.pos[m] for m in self.ms if m >= H]
        jetR = mm(self.J[:, R], Bt[:, R].T)  # (H, k)
        cons = [Bt[:, i] % PR for i in ov]
        cons += [jetR[j] for j in range(H) if j not in (H - 3, H - 2, H - 1)]
        Z = nullspace_mod([list(map(int, r)) for r in cons], Bt.shape[0])
        if Z.shape[0] == 0:
            return False
        top = mm(jetR[[H - 3, H - 1]], Z.T)
        return bool(np.any(top))

    def optimum(self):
        costs = set()
        for b0 in self.ms:
            for a1 in range(b0, self.ms[-1] + 1):
                cc = self.cost(b0, a1)
                if cc is not None:
                    costs.add(round(cc, 12))
        costs = sorted(costs)
        lo, hi = 0, len(costs) - 1
        assert self.feasible(costs[hi])
        while lo < hi:
            mid = (lo + hi) // 2
            if self.feasible(costs[mid]):
                hi = mid
            else:
                lo = mid + 1
        return costs[lo]

    def paper(self):
        H = self.H
        return max(self.cost(-1 - s, H - 1 - s) for s in range(-H, H + 1) if self.cost(-1 - s, H - 1 - s) is not None)


if __name__ == '__main__':
    hs = [int(a) for a in sys.argv[1:]] or [4, 5, 6]
    for model in ('sqrt', 'dims', 'cdims'):
        print(f'model={model}')
        print('   h   N=p(h)   paper rho   optimum rho*   (rho* - paper)')
        for h in hs:
            M = Model(h, model)
            pc, oc = M.paper() / M.norm(), M.optimum() / M.norm()
            print(f'{h:4d} {M.N:8d}    {pc:.4f}      {oc:.4f}       {oc - pc:+.4f}', flush=True)
