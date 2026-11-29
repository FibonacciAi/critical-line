"""Exact checks for DICTIONARY.md (SAT Appendix B  vs  RH Fock/theta machinery).

All arithmetic is exact (Python ints / Fractions), using ../rho_barrier/fock.py.
Usage: python3 dictionary_checks.py [hmax]      (default hmax = 6; output in dictionary_checks.out)

D1  CCR: nabla_k nabla_{-l} - nabla_{-l} nabla_k = k[k=l]; with D_k = nabla_k / k = d/dt_k this is the
    RH relation  Fock.lowerOp_raiseOp  (lower_a raise_b = raise_b lower_a + [a=b]) for signs all +1.
D2  Grading: omega = t_1^2/2 (the Heisenberg conformal vector). omega[0] = sum_k nabla_{-k} nabla_k
    = sum_k k t_k d/dt_k = weilDeriv(diag(1,2,...,N)) acts as E on V_E; omega[-1] = L_1 = sum nabla_{-k} nabla_{k+1}.
D3  Lemma 10 labels are the FHL contragredient map:  a_mu = exp(L_1) (-1)^{L_0} sigma t^mu,
    sigma t^mu = (-1)^{len mu} t^mu;  and  (Theta c)[-h] b = F(c, b)  for all c, b in V_h, where
    Theta = exp(L_1)(-1)^{L_0} sigma and F(P, Q) = P(D)Q(0), D_k = k d/dt_k (RH's fockPairing with metric diag(k)).
D4  Finite modes {1..N} in (47) (the polynomial Fock model C[t_1..t_N] of U(N) used by the RH proof):
    full Lemma 9 (all s) vs the Theorem-B content on V_h ((a) for s in I, sum over I = <a,b> Id).
D6  Eight-square: the L_x of Appendix H (73) lie in the finite Heisenberg (Pauli) group of F_2^3.
D5  Torus test: Q_s(t_1, t_1) = c_{s-1} - 2 c_s + c_{s+1}, c_r = t_1[r] t_1[-r] (a function of the
    number operators: in weilDeriv(torus) + scalars). For general monomial labels, how often is Q_s(a,b)
    diagonal in the monomial basis (= commutes with the torus U(1)^N)?
"""
import sys, os, itertools
from fractions import Fraction
from math import comb, factorial
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'rho_barrier'))
from fock import Fock, partitions, Qs_apply, pairing, lemma10_labels, add_to, ins, rem  # noqa: E402

HMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
F = Fock()


def clean(d):
    return {m: v for m, v in d.items() if v}


def nab(k, f):
    """nabla_k (k>0: k d/dt_k ; k<0: multiply by t_{-k})."""
    out = {}
    for m, c in f.items():
        if k < 0:
            add_to(out, ins(m, -k), c)
        else:
            mult = m.count(k)
            if mult:
                add_to(out, rem(m, k), c * k * mult)
    return out


def lin(*pairs):
    out = {}
    for c, f in pairs:
        for m, v in f.items():
            add_to(out, m, c * v)
    return out


omega = {(1, 1): Fraction(1, 2)}


def L(n, f):
    """Virasoro L_n via the paper's modes: L_n = omega[-n]."""
    return F.op(omega, -n, f)


def expL1(f):
    out, term, j = dict(f), dict(f), 1
    while term:
        term = {m: Fraction(v, j) for m, v in L(1, term).items()}
        term = clean(term)
        for m, v in term.items():
            add_to(out, m, v)
        j += 1
    return out


def fock_pair(P, Q):
    """F(P,Q) = P(D) Q at 0, D_k = k d/dt_k."""
    tot = 0
    for m, c in P.items():
        g = dict(Q)
        for k in m:
            g = nab(k, g)
        tot += c * g.get((), 0)
    return tot


def lemma9_ok(Fk, h, E, smax=None):
    smax = E + h + 2 if smax is None else smax
    As = [m for hp in range(0, h + 1) for m in partitions(hp)]
    for a in As:
        for b in partitions(h):
            ap, bp = {a: 1}, {b: 1}
            c = pairing(Fk, ap, bp, h)
            for y in partitions(E):
                f = {y: 1}
                tot = {}
                for s in range(-smax, smax + 1):
                    q = Qs_apply(Fk, ap, bp, h, s, f)
                    if q != Qs_apply(Fk, ap, bp, h, s, f, swapped=True):
                        return False, ('9a', a, b, y, s)
                    if abs(s) > E + h and q:
                        return False, ('9b', a, b, y, s)
                    for m, v in q.items():
                        add_to(tot, m, v)
                if clean(tot) != ({y: c} if c else {}):
                    return False, ('9c', a, b, y)
    return True, None



print("D1. CCR on V_E, E<=6, k,l<=7:", end=' ')
bad = 0
for E in range(7):
    for mu in partitions(E):
        f = {mu: 1}
        for k in range(1, 8):
            for l in range(1, 8):
                lhs = lin((1, nab(k, nab(-l, f))), (-1, nab(-l, nab(k, f))))
                want = {mu: k} if k == l else {}
                bad += clean(lhs) != want
print("failures =", bad)

print("D2. omega[0] = E on V_E, omega[0] = sum nabla_{-k}nabla_k, omega[-1] = sum nabla_{-k}nabla_{k+1}, E<=7:", end=' ')
bad = 0
for E in range(8):
    for mu in partitions(E):
        f = {mu: 1}
        l0 = clean(L(0, f))
        s0 = lin(*[(1, nab(-k, nab(k, f))) for k in range(1, E + 1)])
        l1 = clean(L(1, f))
        s1 = lin(*[(1, nab(-k, nab(k + 1, f))) for k in range(1, E + 1)])
        bad += (l0 != clean({mu: E})) + (clean(s0) != l0) + (clean(s1) != l1)
print("failures =", bad)

print("D3. Lemma 10 labels = exp(L1)(-1)^L0 sigma t^mu, and (Theta c)[-h] b = F(c,b):")
for h in range(1, HMAX + 2):
    ok_lab, ok_form = True, True
    labs = lemma10_labels(h)
    for mu, a_mu, _ in labs:
        theta = expL1({mu: (-1) ** (h + len(mu))})
        ok_lab &= clean(theta) == clean(a_mu)
    P = partitions(h)
    for c in P:
        th = expL1({c: (-1) ** (h + len(c))})
        for b in P:
            ok_form &= pairing(F, th, {b: 1}, h) == fock_pair({c: 1}, {b: 1})
    print("   h=%d: labels %s, form %s" % (h, ok_lab, ok_form))


def lemma9_I(Fk, h, N):
    """Theorem-B version on V_h: (a) for s in I = [-2h, 2h]; (c') sum_{s in I} Q_s = <a,b> Id.
    Also returns whether sum over ALL s (a-first form, |s| <= N + 2h + 2) is 0 (the 'anomaly' moved
    to the edge of the mode set) for every (a, b, y)."""
    As = [m for hp in range(0, h + 1) for m in partitions(hp)]
    okI, all_zero = True, True
    for a in As:
        for b in partitions(h):
            ap, bp = {a: 1}, {b: 1}
            c = pairing(Fk, ap, bp, h)
            for y in partitions(h):
                f = {y: 1}
                totI, totall = {}, {}
                for s in range(-(N + 2 * h + 2), N + 2 * h + 3):
                    q = Qs_apply(Fk, ap, bp, h, s, f)
                    if abs(s) <= 2 * h:
                        okI &= q == Qs_apply(Fk, ap, bp, h, s, f, swapped=True)
                        for m, v in q.items():
                            add_to(totI, m, v)
                    for m, v in q.items():
                        add_to(totall, m, v)
                okI &= clean(totI) == ({y: c} if c else {})
                all_zero &= not clean(totall)
    return okI, all_zero


print("D4. Modes restricted to {1..N} (the polynomial Fock model C[t_1..t_N] of U(N)), on V_h:")
print("    full Lemma 9 (all s) never holds for N <= 6h+3 [checked by lemma9_ok]; Theorem-B version below.")
for h in range(1, min(HMAX, 4) + 1):
    full = any(lemma9_ok(Fock(S=frozenset(range(1, N + 1))), h, h, smax=N + 2 * h + 2)[0]
               for N in range(1, 6 * h + 4))
    rows = []
    for N in range(1, 5 * h + 3):
        okI, z = lemma9_I(Fock(S=frozenset(range(1, N + 1))), h, N)
        rows.append((N, okI, z))
    nmin = next((N for N, o, z in rows if o and all(o2 for N2, o2, z2 in rows if N2 >= N)), None)
    print("   h=%d: full Lemma 9 for some N<=6h+3: %s;  (a)+(c') on I hold for all N >= %s (4h=%d);"
          " sum over all s = 0 for N in that range: %s"
          % (h, full, nmin, 4 * h, all(z for N, o, z in rows if nmin and N >= nmin)))

print("D5. Q_s(t1,t1) = c_{s-1} - 2c_s + c_{s+1}, c_r = t1[r]t1[-r]  on V_E, E<=6:", end=' ')
bad = 0
t1 = {(1,): 1}
for E in range(7):
    for mu in partitions(E):
        f = {mu: 1}
        for s in range(-E - 3, E + 4):
            q = Qs_apply(F, t1, t1, 1, s, f)
            c = lambda r: F.op(t1, r, F.op(t1, -r, f))
            want = lin((1, c(s - 1)), (-2, c(s)), (1, c(s + 1)))
            bad += clean(q) != clean(want)
            bad += any(m != mu for m in q)  # diagonal
print("failures =", bad)
print("    Q_s(a,b) diagonal in the monomial basis on V_h (torus-equivariant), all monomial a (wt<=h), b (wt h), all s:")
for h in range(1, HMAX):
    tot = diag = 0
    for a in [m for hp in range(0, h + 1) for m in partitions(hp)]:
        for b in partitions(h):
            for s in range(-2 * h, 2 * h + 1):
                cols = [Qs_apply(F, {a: 1}, {b: 1}, h, s, {y: 1}) for y in partitions(h)]
                if all(not q for q in cols):
                    continue
                tot += 1
                diag += all(set(q) <= {y} for q, y in zip(cols, partitions(h)))
    print("   h=%d: %d of %d nonzero Q_s are diagonal" % (h, diag, tot))

print("D6. Eight-square (Lemma 2, eq. 27/30/74) inside the finite Heisenberg group of F_2^3:")
import numpy as np
B3 = list(itertools.product((0, 1), repeat=3))
idx = {p: i for i, p in enumerate(B3)}


def phi(p, q):
    return (sum(p[i] * q[j] for i in range(3) for j in range(i, 3))
            + q[0] * p[1] * p[2] + p[0] * q[1] * p[2] + p[0] * p[1] * q[2]) % 2


def Lmat(x):
    M = np.zeros((8, 8), dtype=int)
    for y in B3:
        k = tuple((a + b) % 2 for a, b in zip(x, y))
        M[idx[k], idx[y]] = (-1) ** phi(x, y)
    return M


Ls = {x: Lmat(x) for x in B3}
hr = all(np.array_equal(Ls[v].T @ Ls[x] + Ls[x].T @ Ls[v], 2 * (x == v) * np.eye(8, dtype=int))
         for x in B3 for v in B3)
# sigma(x, .) is a character of y: phi(x, y+y') = phi(x, y) + phi(x, y') mod 2
charq = all((phi(x, tuple((a + b) % 2 for a, b in zip(y, z))) - phi(x, y) - phi(x, z)) % 2 == 0
            for x in B3 for y in B3 for z in B3)
w = {x: tuple(phi(x, tuple(int(i == j) for j in range(3))) for i in range(3)) for x in B3}
lin_w = all(tuple((a + b) % 2 for a, b in zip(w[x], w[v])) == w[tuple((a + b) % 2 for a, b in zip(x, v))]
            for x in B3 for v in B3)
# group generated by the L_x
seen = {np.eye(8, dtype=int).tobytes()}
frontier = [np.eye(8, dtype=int)]
while frontier:
    new = []
    for g in frontier:
        for L_ in Ls.values():
            h_ = L_ @ g
            kb = h_.tobytes()
            if kb not in seen:
                seen.add(kb)
                new.append(h_)
    frontier = new
assoc = sum(not (np.array_equal(Ls[x] @ Ls[v], Ls[tuple((a + b) % 2 for a, b in zip(x, v))]) or
                 np.array_equal(Ls[x] @ Ls[v], -Ls[tuple((a + b) % 2 for a, b in zip(x, v))]))
            for x in B3 for v in B3)
print("   Hurwitz-Radon (74) for all x, v: %s" % hr)
print("   each L_x = (translation by x) o (character y -> (-1)^{w(x).y}): %s;  w(x) = %s" % (charq, w))
print("   x -> w(x) linear (i.e. x -> L_x a homomorphism up to sign): %s;  pairs (x,v) with L_x L_v != +-L_{x+v}: %d of 64"
      % (lin_w, assoc))
print("   order of the group generated by the eight L_x: %d (real Pauli group of 3 qubits has order 128)" % len(seen))
