"""Small exact linear-algebra toolkit (no floating point anywhere).

rank_exact(M)      : rank over Q of an integer matrix (fraction-free Bareiss elimination).
rank_mod(M, p)     : rank over F_p (numpy, p < 2^31); only used as a fast *lower bound*
                     (rank_Q >= rank_p always) and for picking independent rows.
nullspace_Q(M)     : basis of the right nullspace over Q (Fractions), for small matrices.
tall_nullspace(M)  : exact right nullspace of a tall integer matrix with few columns:
                     pick rows independent mod p, solve exactly on them, then VERIFY the
                     result exactly on every row (so the answer is exact, not probabilistic).
"""
from fractions import Fraction
import numpy as np

PR = 2147483629  # prime < 2^31


def rank_exact(M):
    A = [list(map(int, r)) for r in M]
    A = [r for r in A if any(r)]
    if not A:
        return 0
    nr, nc = len(A), len(A[0])
    r, prev = 0, 1
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pr = A[r][c]
        rowr = A[r]
        for i in range(r + 1, nr):
            ai = A[i]
            aic = ai[c]
            if aic == 0:
                A[i] = [(pr * x) // prev for x in ai] if prev != 1 else [pr * x for x in ai]
            else:
                A[i] = [(pr * ai[k] - aic * rowr[k]) // prev for k in range(nc)]
        prev = pr
        r += 1
        if r == nr:
            break
    return r


def rank_mod(M, p=PR):
    A = np.array([[int(v) % p for v in row] for row in M], dtype=np.int64)
    if A.size == 0:
        return 0
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - np.outer(col[nzr], A[r])) % p
        r += 1
        if r == rows:
            break
    return r


def rref_Q(M):
    """Reduced row echelon form over Q. Returns (R, pivots)."""
    A = [[Fraction(x) for x in row] for row in M]
    if not A:
        return [], []
    nr, nc = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(nc):
        p = next((i for i in range(r, nr) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return A[:r], piv


def nullspace_Q(M, ncols=None):
    if not M:
        n = ncols
        return [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    nc = len(M[0])
    R, piv = rref_Q(M)
    free = [c for c in range(nc) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * nc
        v[f] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i][f]
        basis.append(v)
    return basis


def span_basis(vectors):
    """Echelon basis (over Q) of the span of the given vectors."""
    vs = [v for v in vectors if any(x != 0 for x in v)]
    if not vs:
        return []
    R, _ = rref_Q(vs)
    return R


def in_span(basis, v):
    if not any(x != 0 for x in v):
        return True
    if not basis:
        return False
    return len(span_basis(basis + [v])) == len(span_basis(basis))


def intersect(B1, B2, dim):
    """Basis of span(B1) ∩ span(B2) in Q^dim."""
    if not B1 or not B2:
        return []
    # solve sum a_i B1_i = sum b_j B2_j
    M = [[B1[i][k] for i in range(len(B1))] + [-B2[j][k] for j in range(len(B2))] for k in range(dim)]
    ns = nullspace_Q(M)
    out = []
    for n in ns:
        v = [sum(n[i] * B1[i][k] for i in range(len(B1))) for k in range(dim)]
        out.append(v)
    return span_basis(out)


def tall_nullspace(M, p=PR):
    """Exact right nullspace over Q of integer matrix M (list of rows), few columns.
    Returns (basis as integer vectors, rank)."""
    ncols = len(M[0])
    # greedy row selection mod p
    sel, basis_mod = [], []
    piv_rows = {}
    for i, row in enumerate(M):
        v = [int(x) % p for x in row]
        for c, (pr, prow) in piv_rows.items():
            if v[c]:
                f = v[c]
                v = [(a - f * b) % p for a, b in zip(v, prow)]
        nzc = next((c for c in range(ncols) if v[c]), None)
        if nzc is None:
            continue
        inv = pow(v[nzc], p - 2, p)
        v = [(a * inv) % p for a in v]
        for c in list(piv_rows):
            pr, prow = piv_rows[c]
            if prow[nzc]:
                f = prow[nzc]
                piv_rows[c] = (pr, [(a - f * b) % p for a, b in zip(prow, v)])
        piv_rows[nzc] = (i, v)
        sel.append(i)
        if len(sel) == ncols:
            break
    sub = [list(map(int, M[i])) for i in sel]
    ns = nullspace_Q(sub, ncols) if sub else nullspace_Q([], ncols)
    # make integer
    ints = []
    for v in ns:
        den = 1
        for x in v:
            den = den * x.denominator // np.gcd(den, x.denominator)
        ints.append([int(x * den) for x in v])
    # exact verification on all rows
    for row in M:
        for v in ints:
            if sum(int(a) * b for a, b in zip(row, v)) != 0:
                raise RuntimeError('mod-p row selection missed a row: rank deficit mod p')
    return ints, ncols - len(ints)
