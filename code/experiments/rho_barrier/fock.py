"""Exact implementation of Appendix B (eqs. 47, 48, Lemmas 9, 10) of
"A 2^{o(n)} time algorithm for 3-SAT", generalised to a restricted mode set S.

V = Q[t_1, t_2, ...]; monomial t^mu stored as a nonincreasing tuple mu.
nabla_{-l} f = t_l f ; nabla_k f = k d f / d t_k   (k, l >= 1).

a[r] for a monomial t^mu is defined by recursion (O2) of the paper:
  a[r] = sum_{l>=n} C(l-1,n-1) nabla_{-l} a'[r-l] + sum_{k>=1} C(-k-1,n-1) a'[r+k] nabla_k
  (a = t_n a'),  1[r] = [r=0] Id.
With S given (a set of allowed mode indices), l and k are restricted to S
("same nabla operators, restricted to the sub-Fock space Q[t_k : k in S]").
All arithmetic is in Python integers (exact).
"""
from functools import lru_cache
from math import comb
import itertools


def gbinom(m, j):
    """Generalised binomial C(m, j) for any integer m, j >= 0."""
    if j < 0:
        return 0
    num = 1
    for t in range(j):
        num *= (m - t)
    den = 1
    for t in range(1, j + 1):
        den *= t
    return num // den


def partitions(E, parts=None, maxpart=None):
    """Partitions of E (nonincreasing tuples) with parts in `parts` (None = all)."""
    if maxpart is None:
        maxpart = E
    if E == 0:
        return [()]
    out = []
    for p in range(min(E, maxpart), 0, -1):
        if parts is not None and p not in parts:
            continue
        for rest in partitions(E - p, parts, p):
            out.append((p,) + rest)
    return out


def ins(mono, l):
    lst = list(mono) + [l]
    lst.sort(reverse=True)
    return tuple(lst)


def rem(mono, k):
    lst = list(mono)
    lst.remove(k)
    return tuple(lst)


def add_to(d, key, val):
    if val:
        v = d.get(key, 0) + val
        if v:
            d[key] = v
        else:
            d.pop(key, None)


class Fock:
    def __init__(self, S=None, project=False):
        """S: None (all modes) or a frozenset of allowed mode indices.
        project: if True, operators are the FULL a[r] followed by projection
        onto Q[t_k : k in S] (option (i)); if False, modes restricted to S
        inside (47) (option (ii))."""
        self.S = S
        self.project = project
        self.cache = {}

    def allowed(self, k):
        return self.S is None or self.project or k in self.S

    def in_space(self, mono):
        return self.S is None or all(p in self.S for p in mono)

    def op_mono(self, a, r, mono):
        """a[r] applied to monomial `mono`; a is a monomial (tuple). Returns dict."""
        key = (a, r, mono)
        c = self.cache.get(key)
        if c is not None:
            return c
        E = sum(mono)
        res = {}
        if E + r < 0:
            pass
        elif a == ():
            if r == 0:
                res = {mono: 1}
        else:
            n = a[0]
            ap = a[1:]
            # creation part: l >= n, target weight of a'[r-l] f is E + r - l >= 0
            for l in range(n, E + r + 1):
                if not self.allowed(l):
                    continue
                cf = comb(l - 1, n - 1)
                if cf == 0:
                    continue
                inner = self.op_mono(ap, r - l, mono)
                for m2, v in inner.items():
                    add_to(res, ins(m2, l), cf * v)
            # annihilation part: k >= 1 part of mono
            for k in sorted(set(mono)):
                if not self.allowed(k):
                    continue
                cf = gbinom(-k - 1, n - 1)
                mult = mono.count(k)
                m1 = rem(mono, k)
                inner = self.op_mono(ap, r + k, m1)
                for m2, v in inner.items():
                    add_to(res, m2, cf * k * mult * v)
        self.cache[key] = res
        return res

    def op(self, a_poly, r, f):
        """a_poly: dict mono->coef (label); f: dict mono->coef (vector)."""
        out = {}
        for a, ca in a_poly.items():
            for m, cm in f.items():
                for m2, v in self.op_mono(a, r, m).items():
                    add_to(out, m2, ca * cm * v)
        if self.project and self.S is not None:
            out = {m: v for m, v in out.items() if self.in_space(m)}
        return out


def weight_split(a_poly):
    d = {}
    for m, c in a_poly.items():
        d.setdefault(sum(m), {})[m] = c
    return d


def a_bracket(a_poly, i, h):
    """a<i> = sum_{h'} C(h'+h, i) abar_{h'}."""
    out = {}
    for hp, comp in weight_split(a_poly).items():
        cf = comb(hp + h, i)
        if cf:
            for m, c in comp.items():
                add_to(out, m, cf * c)
    return out


def Qs_apply(F, a_poly, b_poly, h, s, f, swapped=False):
    """Q_s(a,b) f (eq. 48); swapped=True: factors exchanged in every product."""
    out = {}
    for i in range(0, 2 * h + 1):
        ai = a_bracket(a_poly, i, h)
        if not ai:
            continue
        sg = (-1) ** i
        if not swapped:
            g = F.op(ai, s - h + i, F.op(b_poly, h - s - i, f))
        else:
            g = F.op(b_poly, h - s - i, F.op(ai, s - h + i, f))
        for m, v in g.items():
            add_to(out, m, sg * v)
    return out


def pairing(F, a_poly, b_poly, h):
    """a[-h] b, a number (coefficient of the empty monomial)."""
    return F.op(a_poly, -h, b_poly).get((), 0)


def lemma10_labels(h):
    """a_mu = prod_i (-1)^{mu_i - 1} y_{mu_i},  y_n = sum_j C(n,j) t_j ;
    b_mu = (h!/z_mu) t^mu."""
    from math import factorial
    labs = []
    for mu in partitions(h):
        poly = {(): 1}
        for part in mu:
            y = {(j,): comb(part, j) for j in range(1, part + 1)}
            new = {}
            for m1, c1 in poly.items():
                for m2, c2 in y.items():
                    add_to(new, ins(m1, m2[0]) if m1 else m2, c1 * c2)
            poly = {m: c * (-1) ** (part - 1) for m, c in new.items()}
        z = 1
        for k in set(mu):
            mk = mu.count(k)
            z *= k ** mk * factorial(mk)
        b = {mu: factorial(h) // z}
        labs.append((mu, poly, b))
    return labs
