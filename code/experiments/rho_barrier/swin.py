"""NOTES §5: short-window search.  Usage: python3 swin.py hmin hmax > swin.out

All arithmetic exact (Python integers / Fractions; ranks over Q certified: a mod-p rank is a
lower bound for the Q-rank, accepted only when it meets an upper bound (matrix size or a proven
factorisation bound); otherwise exact Bareiss elimination).

Parts
 [S] structure of the universal operator space U on V_h (homogeneous labels):
     commutator formula A_m - B_m = sum_j C(m,j) K_j, ker kappa (relations among the K_j),
     independence of {A_m}_{m=-1}^{2h-1} with the K_j, and the subspace of U of shape Phi(x,v)[y=u].
 [P] the paper's pieces Q_s (window 2h+1): exactness, sum rule, true ranks
     (homogeneous labels and the paper's Lemma-10 labels).
 [R] Borcherds-shortened pieces W^(r)(p) (window r+1 in the a-b form, correction L = sum_j C(p,j)K_{r+j})
     and the decompositions S_r (split every Q_s into 2h-r+1 window-(r+1) pieces; merged version too):
     exact sum check, true ranks, rho_eff; true ranks of the corrections K_j.
 [G] gamma-model (dimension-count costs of the a-b / b-a forms): exact optimum over ALL universal
     decompositions (pieces in U) with max piece cost minimised, per window bound; model cost of S_r pieces.
"""
import sys
import math
import random
import time
from fractions import Fraction
from math import comb
from fock import gbinom, Qs_apply, lemma10_labels, partitions
from swin_ops import Ops, lin
from exact_la import rank_exact, rank_mod, tall_nullspace, nullspace_Q, span_basis, rref_Q

sys.setrecursionlimit(10000)


from count import partition_numbers
_PN = partition_numbers(400)


def pnum(n):
    return _PN[n] if n >= 0 else 0


class Echelon:
    """Incremental exact row-echelon basis over Q."""

    def __init__(self):
        self.rows = {}  # pivot col -> normalised row (Fractions)

    def reduce(self, v):
        v = list(v)
        for c, r in self.rows.items():
            if v[c] != 0:
                f = v[c]
                v = [a - f * b for a, b in zip(v, r)]
        return v

    def add(self, v):
        v = self.reduce(v)
        c = next((i for i, x in enumerate(v) if x != 0), None)
        if c is None:
            return False
        inv = 1 / v[c]
        v = [x * inv for x in v]
        for k in list(self.rows):
            r = self.rows[k]
            if r[c] != 0:
                f = r[c]
                self.rows[k] = [a - f * b for a, b in zip(r, v)]
        self.rows[c] = v
        return True

    def basis(self):
        return list(self.rows.values())


def det_nonzero(M):
    """Exact: is the rational square matrix M invertible?"""
    den = 1
    for row in M:
        for x in row:
            den = den * Fraction(x).denominator // math.gcd(den, Fraction(x).denominator)
    Mi = [[int(Fraction(x) * den) for x in row] for row in M]
    return rank_fast(Mi) == len(M)


def rank_fast(M, ub=None):
    """Exact Q-rank. rank_mod is a lower bound; accept it if it equals an upper bound."""
    if not M or not M[0]:
        return 0
    r = rank_mod(M)
    cap = min(len(M), len(M[0]))
    if r == cap or (ub is not None and r == ub):
        return r
    return rank_exact(M)


def log2(x):
    return math.log2(x) if x > 0 else float('-inf')


def ranks_of(O, T, ub_col=None, ub_row=None):
    if not any(T):
        return 0, 0
    return rank_fast(O.row_flat(T), ub_row), rank_fast(O.col_flat(T), ub_col)


# ----------------------------------------------------------------------------------------------
def part_S(O):
    h, N = O.h, O.N
    S = N ** 4
    H = 2 * h
    out = {}
    # commutator formula, vanishing ranges
    ok = True
    for m in range(-2 * h - 3, 4 * h + 2):
        lhs = [x - y for x, y in zip(O.A(m), O.B(m))]
        rhs = lin([(gbinom(m, j), O.K(j)) for j in range(H)], S)
        ok &= lhs == rhs
    zeroA = all(not any(O.A(m)) for m in range(-2 * h - 3, -1))
    zeroB = all(not any(O.B(m)) for m in range(H, 4 * h + 2))
    print(f'[S] h={h} N={N}: A_m - B_m = sum_j C(m,j) K_j for m in [{-2*h-3},{4*h+1}]: {ok};'
          f' A_m=0 (m<=-2): {zeroA}; B_m=0 (m>=2h): {zeroB}')
    # ker kappa
    Kcols = [O.K(j) for j in range(H)]
    rows = [[Kc[i] for Kc in Kcols] for i in range(S)]
    rows = [r for r in rows if any(r)]
    ker, rk = tall_nullspace(rows)
    print(f'[S]   rank kappa = dim span{{K_0..K_{H-1}}} = {rk};  ker kappa basis (coefficient vectors on K_j): {ker}')
    out['ker'] = ker
    # independence of {A_m}_{-1..2h-1} together with K's
    cols = [O.A(m) for m in range(-1, H)] + Kcols
    rows2 = [[c[i] for c in cols] for i in range(S)]
    rows2 = [r for r in rows2 if any(r)]
    ker2, rk2 = tall_nullspace(rows2)
    print(f'[S]   rank of {{A_-1..A_{H-1}}} u {{K_j}} = {rk2}  (= {H+1} + rank kappa: {rk2 == H + 1 + rk});'
          f' relations: {len(ker2)} (all inside ker kappa: {all(all(v[i] == 0 for i in range(H + 1)) for v in ker2)})')
    # elements of U of the shape Phi(x,v)[y=u]
    cond = []
    for x in range(N):
        for v in range(N):
            for y in range(N):
                for u in range(N):
                    i = ((x * N + v) * N + y) * N + u
                    if y != u:
                        r = [c[i] for c in cols]
                    elif y > 0:
                        i0 = ((x * N + v) * N + 0) * N + 0
                        r = [c[i] - c[i0] for c in cols]
                    else:
                        continue
                    if any(r):
                        cond.append(r)
    scal, _ = tall_nullspace(cond)
    # express modulo ker: report which K_j occur
    print(f'[S]   U ∩ {{Phi(x,v)[y=u]}}: dim {len(scal)}; basis vectors have A-part zero: '
          f'{all(all(v[i] == 0 for i in range(H + 1)) for v in scal)}; K-supports: '
          f'{[[j for j in range(H) if v[H + 1 + j]] for v in scal]}')
    cscal = [v[H + 1:] for v in scal]
    out['cscal'] = cscal
    out['generic'] = (rk2 == H + 1 + rk and all(all(v[i] == 0 for i in range(H + 1)) for v in scal)
                      and all(all(v[i] == 0 for i in range(H + 1)) for v in ker2))
    print(f'[S]   generic structure (U = span A_-1..A_{H-1} (+) span K, targets inside span K): {out["generic"]}'
          + ('' if out['generic'] else '  -> accidental small-N relations; gamma-model not applicable'))
    G = O.gram()
    detG = sympy_det(G)
    KH = O.K(H - 1)
    isG = all(KH[((x * N + v) * N + y) * N + u] == (G[x][v] if y == u else 0)
              for x in range(N) for v in range(N) for y in range(N) for u in range(N))
    print(f'[S]   K_{H-1} = G(x,v)[y=u] with G = Gram matrix of a[-h]b: {isG}; det G = {detG} (nonzero: {detG != 0})')
    Phi = {j: [[O.K(j)[((x * N + v) * N) * N] for v in range(N)] for x in range(N)] for j in range(H)}
    out['Phi'] = Phi
    for j in range(H):
        isS = all(O.K(j)[((x * N + v) * N + y) * N + u] == (Phi[j][x][v] if y == u else 0)
                  for x in range(N) for v in range(N) for y in range(N) for u in range(N))
        if isS and any(O.K(j)):
            print(f'[S]   K_{j} (c_j in V_{H-1-j}) = Phi_{j}(x,v)[y=u] with Phi_{j} invertible: {det_nonzero(Phi[j])}')
    # true ranks of each K_j (the "corrections")
    kr = []
    for j in range(H):
        rr, rc = ranks_of(O, O.K(j))
        kr.append((j, H - 1 - j, rr, rc))
    print('[S]   true ranks of the correction operators K_j (c_j in V_w, w=2h-1-j); crossing = N^2 =', N * N)
    print('[S]     ' + '  '.join(f'K{j}(w={w}):{rr}/{rc}' for j, w, rr, rc in kr))
    out['Kranks'] = kr
    return out


def sympy_det(M):
    import sympy
    return sympy.Matrix(M).det()


# ----------------------------------------------------------------------------------------------
def part_P(O):
    h, N = O.h, O.N
    S = N ** 4
    H = 2 * h
    G = O.gram()
    # Q_s via A's and via B's; spot check against fock.Qs_apply
    tot = [0] * S
    worst = 0
    rows = []
    allok = True
    for s in range(-H, H + 1):
        QA = lin([((-1) ** i * comb(H, i), O.A(H - 1 - s - i)) for i in range(H + 1)], S)
        QB = lin([((-1) ** i * comb(H, i), O.B(H - 1 - s - i)) for i in range(H + 1)], S)
        allok &= QA == QB
        tot = [a + b for a, b in zip(tot, QA)]
        if not any(QA):
            continue
        cw = [H - s - i for i in range(H + 1)]  # b-first intermediate weights (col)
        rw = [s + i for i in range(H + 1)]  # a-first (row)
        ubc = sum(pnum(w) for w in cw)
        ubr = sum(pnum(w) for w in rw)
        rr, rc = ranks_of(O, QA, ub_col=ubc, ub_row=ubr)
        cost = log2(rr) + log2(rc)
        worst = max(worst, cost)
        rows.append((s, rr, rc, ubr, ubc))
    # spot check one s against fock.Qs_apply
    a, b, y = O.parts[0], O.parts[-1], O.parts[len(O.parts) // 2]
    spot = all(Qs_apply(O.F, {a: 1}, {b: 1}, h, s, {y: 1}) ==
               {O.parts[u]: val for u in range(N) for val in
                [lin([((-1) ** i * comb(H, i), O.A(H - 1 - s - i)) for i in range(H + 1)], S)
                 [((O.idx[a] * N + O.idx[b]) * N + O.idx[y]) * N + u]] if val}
               for s in range(-H, H + 1))
    sumok = all(tot[((x * N + v) * N + yy) * N + u] == (G[x][v] if yy == u else 0)
                for x in range(N) for v in range(N) for yy in range(N) for u in range(N))
    print(f'[P] h={h}: Q_s(A-form) == Q_s(B-form) for all s: {allok}; matches fock.Qs_apply: {spot};'
          f' sum_s Q_s = G(x,v)[y=u]: {sumok}')
    print('[P]   s: rowrank/colrank (count row,col)  ' + '  '.join(f'{s}:{rr}/{rc}({ur},{uc})' for s, rr, rc, ur, uc in rows))
    rho = worst / (4 * math.log2(N))
    print(f'[P]   paper pieces, homogeneous labels: {len(rows)} pieces, true rho_eff = {rho:.4f}')
    # paper's own Lemma-10 labels (inhomogeneous a_mu)
    rho2, np2 = paper_labels_rho(h)
    print(f'[P]   paper pieces, Lemma-10 labels:    {np2} pieces, true rho_eff = {rho2:.4f}')
    return rho, len(rows), rho2


def paper_labels_rho(h):
    from fock import Fock, a_bracket, add_to
    F = Fock()
    labs = lemma10_labels(h)
    parts = partitions(h)
    N = len(parts)
    idx = {m: j for j, m in enumerate(parts)}
    worst, npieces = 0, 0
    tot = {}
    for s in range(-2 * h, 2 * h + 1):
        T = {}
        for xi, (mu, a, _) in enumerate(labs):
            for vi, (nu, _, b) in enumerate(labs):
                for yi, y in enumerate(parts):
                    out = {}
                    for i in range(0, 2 * h + 1):
                        ai = a_bracket(a, i, h)
                        if not ai:
                            continue
                        g = F.op(ai, s - h + i, F.op(b, h - s - i, {y: 1}))
                        for m, val in g.items():
                            add_to(out, m, (-1) ** i * val)
                    for m, val in out.items():
                        T[(xi, yi, idx[m], vi)] = val
                        tot[(xi, yi, idx[m], vi)] = tot.get((xi, yi, idx[m], vi), 0) + val
        if not T:
            continue
        npieces += 1
        R = [[T.get((x, y, u, v), 0) for u in range(N) for v in range(N)] for x in range(N) for y in range(N)]
        C = [[T.get((x, y, u, v), 0) for y in range(N) for v in range(N)] for x in range(N) for u in range(N)]
        worst = max(worst, log2(rank_fast(R)) + log2(rank_fast(C)))
    fh = math.factorial(h)
    ok = all(tot.get((x, y, u, v), 0) == (fh if (x == v and y == u) else 0)
             for x in range(N) for y in range(N) for u in range(N) for v in range(N))
    assert ok, 'Lemma 10 sum rule failed'
    return worst / (4 * math.log2(N)), npieces


# ----------------------------------------------------------------------------------------------
def W_tensor(O, r, p):
    S = O.N ** 4
    return lin([((-1) ** i * comb(r, i), O.A(p + r - i)) for i in range(r + 1)], S)


def part_R(O, GM):
    h, N = O.h, O.N
    S = N ** 4
    H = 2 * h
    G = O.gram()
    target = [0] * S
    for x in range(N):
        for v in range(N):
            for y in range(N):
                target[((x * N + v) * N + y) * N + y] = G[x][v]
    lg = 4 * math.log2(N)
    table = []
    for r in range(0, H + 1):
        # verify Borcherds for every p used, and get ranks
        pcost = {}
        prk = {}
        bok = True
        for p in range(-1 - r, 4 * h - r):
            WA = W_tensor(O, r, p)
            WB = lin([((-1) ** (r + i) * comb(r, i), O.B(p + i)) for i in range(r + 1)], S)
            L = lin([(gbinom(p, j), O.K(r + j)) for j in range(H - r)], S)
            bok &= WA == [x + y for x, y in zip(WB, L)]
            if not any(WA):
                continue
            ubc = sum(pnum(m + 1) for m in range(p, p + r + 1) if m >= -1)
            rr, rc = ranks_of(O, WA, ub_col=ubc)
            prk[p] = (rr, rc)
            pcost[p] = log2(rr) + log2(rc)
        # decomposition S_r : P_{s,k} = (-1)^{2h-r-k} C(2h-r,k) W^(r)(p_s+k), p_s=-1-s
        gam = {}
        npc = 0
        for s in range(-H, H + 1):
            for k in range(H - r + 1):
                p = -1 - s + k
                c = (-1) ** (H - r - k) * comb(H - r, k)
                gam[p] = gam.get(p, 0) + c
                if p in pcost:
                    npc += 1
        tot = lin([(c, W_tensor(O, r, p)) for p, c in gam.items() if c and p in pcost], S)
        sok = tot == target
        used_unmerged = [p for p in pcost]
        used_merged = [p for p, c in gam.items() if c and p in pcost]
        rho_u = max(pcost[p] for p in used_unmerged) / lg
        rho_m = max(pcost[p] for p in used_merged) / lg if used_merged else float('nan')
        # model (dimension-count) cost of the pieces, using the gamma-model
        if GM is not None:
            mod_u = max(GM.piece_cost_W(r, p)[0] for p in used_unmerged)
            mod_m = max(GM.piece_cost_W(r, p)[0] for p in used_merged)
            sq_u = max(GM.piece_cost_W(r, p, 'sqrt')[0] for p in used_unmerged)
            sq_m = max(GM.piece_cost_W(r, p, 'sqrt')[0] for p in used_merged)
        else:
            mod_u = mod_m = sq_u = sq_m = float('nan')
        # best single shortened piece (ignoring the sum rule): min cost over p
        pbest = min(pcost, key=lambda q: pcost[q])
        table.append((r + 1, npc, len(used_merged), rho_u, rho_m, mod_u, mod_m, sq_u, sq_m, sok, bok))
        print(f'[R] h={h} r={r:2d} window={r+1:2d}: Borcherds exact {bok}; sum S_r = G[y=u] {sok};'
              f' pieces unmerged {npc} / merged {len(used_merged)} (p={sorted(used_merged)});'
              f' true rho_eff {rho_u:.3f} / {rho_m:.3f}; model rho dims {mod_u:.3f} / {mod_m:.3f}, sqrt {sq_u:.3f} / {sq_m:.3f}', flush=True)
        print(f'[R]     ranks row/col by p: ' + ' '.join(f'{p}:{prk[p][0]}/{prk[p][1]}' for p in sorted(prk)))
    return table


# ----------------------------------------------------------------------------------------------
class GammaModel:
    """Coefficient-sequence model of U (exact, given part [S]).
    A piece = finitely supported gamma on Z with jet(gamma) in ker kappa, where
    jet(gamma)_j = sum_m gamma_m C(m,j) (j<2h).  Its a-b form is sum_{m>=-1} gamma_m A_m, its b-a form
    sum_{m<=2h-1} gamma_m B_m.  Operator: X = sum_{m in[-1,2h-1]} gamma_m A_m + kappa(jet(gamma|_{m>=2h})).
    Costs (dimension count of the two forms, interval hull I=[b0,a1] of the support):
      dims : log2 sum_{m in I, m>=-1} p(m+1) + log2 sum_{m in I, m<=2h-1} p(2h-1-m)
      sqrt : sqrt(min(4h, max col weight)) + sqrt(min(4h, max row weight))   (asymptotic surrogate)
    """

    def __init__(self, O, S_out):
        self.O = O
        h = self.h = O.h
        H = self.H = 2 * h
        self.N = O.N
        self.mlo, self.mhi = -2 * h - 4, 4 * h + 2
        self.ms = list(range(self.mlo, self.mhi + 1))
        self.pos = {m: i for i, m in enumerate(self.ms)}
        self.P = {m: [Fraction(gbinom(m, j)) for j in range(H)] for m in self.ms}
        ker = [[Fraction(x) for x in v] for v in S_out['ker']]
        self.ker = ker
        self.Lam = nullspace_Q(ker, H) if ker else [[Fraction(int(i == j)) for j in range(H)] for i in range(H)]
        cs = [[Fraction(x) for x in v] for v in S_out['cscal']]
        self.LamS = nullspace_Q(cs, H) if cs else self.Lam
        self.Phi = S_out['Phi']
        self.Vcache = {}

    # costs -------------------------------------------------------------------
    def weights(self, b0, a1):
        h, H = self.h, self.H
        cw = [m + 1 for m in range(b0, a1 + 1) if m >= -1]
        rw = [H - 1 - m for m in range(b0, a1 + 1) if m <= H - 1]
        return cw, rw

    def cost(self, b0, a1, model):
        cw, rw = self.weights(b0, a1)
        if not cw or not rw:
            return None
        if model == 'dims':
            return log2(sum(pnum(w) for w in cw)) + log2(sum(pnum(w) for w in rw))
        if model == 'sqrt':
            return math.sqrt(min(4 * self.h, max(cw))) + math.sqrt(min(4 * self.h, max(rw)))
        raise ValueError

    def norm(self, model):
        return 4 * math.log2(self.N) if model == 'dims' else 4 * math.sqrt(self.h)

    # spaces ------------------------------------------------------------------
    def jet(self, gamma):  # gamma: dict m->Fraction
        H = self.H
        return [sum(c * self.P[m][j] for m, c in gamma.items()) for j in range(H)]

    def V(self, b0, a1):
        key = (b0, a1)
        if key not in self.Vcache:
            ms = list(range(b0, a1 + 1))
            M = [[sum(l[j] * self.P[m][j] for j in range(self.H)) for m in ms] for l in self.Lam]
            ns = nullspace_Q(M, len(ms)) if M else nullspace_Q([], len(ms))
            vecs = []
            for n in ns:
                v = [Fraction(0)] * len(self.ms)
                for k, m in enumerate(ms):
                    v[self.pos[m]] = n[k]
                vecs.append(v)
            self.Vcache[key] = vecs
        return self.Vcache[key]

    def feasible(self, basis):
        """Is there gamma in span(basis) with alpha(gamma)=0, jetR(gamma) in C_scal and Phi invertible?"""
        H = self.H
        if not basis:
            return False, None
        cons = []
        for m in range(-1, H):
            cons.append([g[self.pos[m]] for g in basis])
        jR = [self.jet({m: g[self.pos[m]] for m in self.ms if m >= H and g[self.pos[m]] != 0}) for g in basis]
        for l in self.LamS:
            cons.append([sum(l[j] * jr[j] for j in range(H)) for jr in jR])
        Z = nullspace_Q(cons, len(basis))
        if not Z:
            return False, None
        # Phi for each Z vector
        N = self.N
        mats = []
        for z in Z:
            jet = [sum(z[i] * jR[i][j] for i in range(len(basis))) for j in range(H)]
            mats.append([[sum(jet[j] * self.Phi[j][x][v] for j in range(H)) for v in range(N)] for x in range(N)])
        rnd = random.Random(7)
        for trial in range(6):
            t = [rnd.randint(-50, 50) for _ in mats]
            M = [[sum(t[i] * mats[i][x][v] for i in range(len(mats))) for v in range(N)] for x in range(N)]
            if det_nonzero(M):
                return True, len(Z)
        return False, len(Z)  # (det vanished at 6 random points; reported as infeasible)

    def optimum(self, model, wmax=None):
        """Least c such that pieces with cost<=c (and hull length<=wmax) can sum to Phi⊗Id, Phi invertible."""
        ivs = []
        for b0 in self.ms:
            for a1 in self.ms:
                if a1 < b0:
                    continue
                if wmax is not None and a1 - b0 + 1 > wmax:
                    continue
                c = self.cost(b0, a1, model)
                if c is None:
                    continue
                ivs.append((c, b0, a1))
        ivs.sort()
        ech = Echelon()
        i = 0
        while i < len(ivs):
            c = ivs[i][0]
            grew = False
            while i < len(ivs) and ivs[i][0] <= c + 1e-12:
                _, b0, a1 = ivs[i]
                for g in self.V(b0, a1):
                    grew |= ech.add(g)
                i += 1
            if grew:
                ok, _ = self.feasible(ech.basis())
                if ok:
                    return c
        return None

    def paper_cost(self, model):
        H = self.H
        return max(self.cost(-1 - s, H - 1 - s, model) for s in range(-H, H + 1)
                   if self.cost(-1 - s, H - 1 - s, model) is not None)

    def min_window(self):
        """Smallest hull length w for which some interval of length w carries a nonzero piece
        (nonzero operator X), and the positions where it occurs."""
        for w in range(1, 3 * self.H):
            hits = []
            for b0 in self.ms:
                a1 = b0 + w - 1
                if a1 > self.mhi:
                    break
                for g in self.V(b0, a1):
                    if self.X_nonzero(g):
                        hits.append(b0)
                        break
            if hits:
                return w, hits
        return None, []

    def X_nonzero(self, g):
        H = self.H
        if any(g[self.pos[m]] != 0 for m in range(-1, H)):
            return True
        jr = self.jet({m: g[self.pos[m]] for m in self.ms if m >= H and g[self.pos[m]] != 0})
        # zero iff jr in ker
        return len(span_basis(self.ker + [jr])) > len(span_basis(self.ker)) if self.ker else any(jr)

    def piece_cost_W(self, r, p, model='dims'):
        """Model cost of W^(r)(p): its alpha on [-1,2h-1] is forced; extend left/right minimally."""
        H = self.H
        a = {m: Fraction((-1) ** (p + r - m) * comb(r, p + r - m)) for m in range(p, p + r + 1)}
        alpha = {m: c for m, c in a.items() if -1 <= m <= H - 1}
        jetX = self.jet({m: c for m, c in a.items() if m >= H})
        tl = [-x - y for x, y in zip(self.jet(alpha), jetX)]

        def reach(target, cand):
            for L in range(0, len(cand) + 1):
                sp = [self.P[m] for m in cand[:L]] + self.ker
                if len(span_basis(sp + [target])) == len(span_basis(sp)) if sp else not any(target):
                    return L
            return None
        L = reach(tl, list(range(-2, self.mlo - 1, -1)))
        R = reach(jetX, list(range(H, self.mhi + 1)))
        lo = [m for m in alpha] + ([-1 - L] if L else [])
        hi = [m for m in alpha] + ([H - 1 + R] if R else [])
        b0 = min(lo) if lo else (-1 - L)
        a1 = max(hi) if hi else (H - 1 + R)
        c = self.cost(b0, a1, model)
        return c / self.norm(model), (b0, a1)


def part_G(GM):
    h = GM.h
    w, hits = GM.min_window()
    print(f'[G] h={h}: shortest hull carrying a nonzero exchangeable piece: length {w} at b0 in {hits}'
          f'  (paper window: {2*h+1})')
    res = {}
    for model in ('dims', 'sqrt'):
        nm = GM.norm(model)
        pc = GM.paper_cost(model) / nm
        oc = GM.optimum(model)
        res[model] = (pc, oc / nm if oc is not None else None)
        line = []
        for wmax in range(2 * h - 1, 2 * h + 4):
            c = GM.optimum(model, wmax)
            line.append(f'w<={wmax}:{(c / nm) if c is not None else float("inf"):.4f}')
        print(f'[G]   model={model}: paper rho={pc:.4f}; optimum over all universal decompositions rho*={res[model][1]:.4f};'
              f' with hull length bound: ' + ' '.join(line), flush=True)
    return res


if __name__ == '__main__':
    hmin = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    hmax = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    summary = []
    for h in range(hmin, hmax + 1):
        t0 = time.time()
        O = Ops(h)
        So = part_S(O)
        if So['generic']:
            GM = GammaModel(O, So)
            g = part_G(GM)
        else:
            GM, g = None, {'dims': (float('nan'),) * 2, 'sqrt': (float('nan'),) * 2}
        rp, npp, rp2 = part_P(O)
        tab = part_R(O, GM)
        N = O.N
        print(f'[B] h={h}: trivial baseline sum_x0 [x=x0][v=x0][y=u]: N={N} pieces, ranks N/N, rho_eff = 0.5000 '
              f'(N = p(h) pieces: not a universal construction)')
        print(f'[T] h={h} done in {time.time() - t0:.0f}s', flush=True)
        summary.append((h, N, rp, rp2, tab, g))
    print('\nSUMMARY  (true = exact ranks; model = dimension count of the a-b / b-a forms incl. corrections)')
    for h, N, rp, rp2, tab, g in summary:
        print(f'h={h} N={N}: paper true rho {rp:.3f} (Lemma-10 labels {rp2:.3f}); model dims: paper {g["dims"][0]:.3f},'
              f' optimum {g["dims"][1]:.3f}; sqrt-surrogate: paper {g["sqrt"][0]:.3f}, optimum {g["sqrt"][1]:.3f}')
        print('   window  #pieces(unmerged/merged)  true rho (unm/mer)  model-dims rho (unm/mer)  model-sqrt rho (unm/mer)')
        for (w, npc, nm, ru, rm, mu, mm, su, sm, sok, bok) in tab:
            print(f'   {w:4d}    {npc:4d}/{nm:3d}              {ru:.3f}/{rm:.3f}        {mu:.3f}/{mm:.3f}'
                  f'                {su:.3f}/{sm:.3f}')
