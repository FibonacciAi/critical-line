"""Universal degree-0 bilinear operators on V_h used in NOTES §5 (short-window search).

Labels: homogeneous a = t^mu, b = t^nu (mu, nu partitions of h) — a basis of V_h on each side.
(Ranks of every flattening are invariant under invertible relabelling of x and of v separately,
so using monomials instead of the dual basis changes nothing; the sum-rule target becomes
G(x,v)[y=u] with G the Gram matrix of the pairing a[-h]b, invertible; see check in swin.py.)

VOA modes vs the paper's brackets: for a of weight w, a_(n) = a[w-1-n] (a[r] raises weight by r).
With wa = wb = E = h, H = 2h, the degree-0 operators on V_h are
  A_m = a_(m) b_(2h-2-m) = a[h-1-m] b[m+1-h]     (b acts first; intermediate weight m+1)
  B_m = b_(2h-2-m) a_(m) = b[m+1-h] a[h-1-m]     (a acts first; intermediate weight 2h-1-m)
  K_j = (a_(j) b)_(2h-2-j) = zero mode of c_j = a[h-1-j] b in V_{2h-1-j}
and the commutator (Borcherds with r=0) formula is  A_m - B_m = sum_j C(m,j) K_j.
Paper: Q_s = sum_{i=0}^{2h} (-1)^i C(2h,i) A_{2h-1-s-i}.

A tensor T is a flat list indexed ((x*N+v)*N+y)*N+u  (value <t^u, X(a_x,b_v) t^y>).
"""
from math import comb
from fock import Fock, partitions, gbinom


class Ops:
    def __init__(self, h):
        self.h = h
        self.F = Fock()
        self.parts = partitions(h)
        self.N = len(self.parts)
        self.idx = {m: i for i, m in enumerate(self.parts)}
        self._c = {}
        self.cache = {}

    def _tensor(self, fn):
        N, idx = self.N, self.idx
        T = [0] * (N ** 4)
        for xi, a in enumerate(self.parts):
            for vi, b in enumerate(self.parts):
                for yi, y in enumerate(self.parts):
                    base = ((xi * N + vi) * N + yi) * N
                    for m, val in fn(a, b, y).items():
                        T[base + idx[m]] = val
        return T

    def A(self, m):
        key = ('A', m)
        if key not in self.cache:
            h, F = self.h, self.F
            self.cache[key] = self._tensor(
                lambda a, b, y: F.op({a: 1}, h - 1 - m, F.op({b: 1}, m + 1 - h, {y: 1})))
        return self.cache[key]

    def B(self, m):
        key = ('B', m)
        if key not in self.cache:
            h, F = self.h, self.F
            self.cache[key] = self._tensor(
                lambda a, b, y: F.op({b: 1}, m + 1 - h, F.op({a: 1}, h - 1 - m, {y: 1})))
        return self.cache[key]

    def cvec(self, a, b, j):
        key = (a, b, j)
        if key not in self._c:
            self._c[key] = self.F.op({a: 1}, self.h - 1 - j, {b: 1})
        return self._c[key]

    def K(self, j):
        key = ('K', j)
        if key not in self.cache:
            F = self.F
            self.cache[key] = self._tensor(
                lambda a, b, y: F.op(self.cvec(a, b, j), 0, {y: 1}) if self.cvec(a, b, j) else {})
        return self.cache[key]

    def gram(self):
        """G[x][v] = a_x[-h] b_v (coefficient of 1)."""
        return [[self.F.op({a: 1}, -self.h, {b: 1}).get((), 0) for b in self.parts] for a in self.parts]

    # ---- flattenings ------------------------------------------------------------
    def row_flat(self, T):
        """(x,y) x (u,v)."""
        N = self.N
        return [[T[((x * N + v) * N + y) * N + u] for u in range(N) for v in range(N)]
                for x in range(N) for y in range(N)]

    def col_flat(self, T):
        """(x,u) x (y,v)."""
        N = self.N
        return [[T[((x * N + v) * N + y) * N + u] for y in range(N) for v in range(N)]
                for x in range(N) for u in range(N)]


def lin(coefs_tensors, size):
    out = [0] * size
    for c, T in coefs_tensors:
        if c:
            for i, t in enumerate(T):
                if t:
                    out[i] += c * t
    return out


def binom_poly(m, j):
    return gbinom(m, j)
