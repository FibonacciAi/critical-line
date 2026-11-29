"""True row/column flattening ranks of the Appendix-B pieces A_s (eq. 53),
with ALL p(h) partitions of h used as labels (N = p(h)), versus
 (i) the crossing's ranks N^2, and
 (ii) the dimension count of (54)/(55): R_row = sum_i p(s+i), R_col = sum_i p(2h-s-i).
Also verifies sum_s A_s = h! [x=v][y=u].
Usage: python3 ranks.py hmax"""
import sys
import math
import numpy as np
from fock import Fock, partitions, a_bracket, lemma10_labels, add_to

P = 2147483629  # prime < 2^31


def rank_mod_p(M, p=P):
    A = np.array(M, dtype=object)
    A = np.array([[int(v) % p for v in row] for row in A], dtype=np.int64)
    r = 0
    rows, cols = A.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        nz = np.nonzero(A[:, c])[0]
        for i in nz:
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
        if r == rows:
            break
    return r


def pieces(h):
    F = Fock()
    labs = lemma10_labels(h)
    parts = partitions(h)
    N = len(parts)
    idx = {m: j for j, m in enumerate(parts)}
    A = {}
    for s in range(-2 * h, 2 * h + 1):
        T = np.zeros((N, N, N, N), dtype=object)  # x, y, u, v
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
                        T[xi, yi, idx[m], vi] = val
        A[s] = T
    return A, N


def main(hmax):
    print('h  N=p(h)  s   rank_row rank_col  Rrow  Rcol   log2(rr*rc)/(4log2 N)  count-based')
    for h in range(2, hmax + 1):
        A, N = pieces(h)
        # sum check
        tot = sum(A.values())
        ok = all(tot[x, y, u, v] == (math.factorial(h) if (x == v and y == u) else 0)
                 for x in range(N) for y in range(N) for u in range(N) for v in range(N))
        worst = 0
        worst_count = 0
        rows = []
        for s, T in A.items():
            if not np.any(T != 0):
                continue
            Mrow = T.reshape(N * N, N * N)  # (x,y) x (u,v)
            Mcol = T.transpose(0, 2, 1, 3).reshape(N * N, N * N)  # (x,u) x (y,v)
            rr, rc = rank_mod_p(Mrow), rank_mod_p(Mcol)
            Rrow = sum(len(partitions(s + i)) for i in range(2 * h + 1) if s + i >= 0)
            Rcol = sum(len(partitions(2 * h - s - i)) for i in range(2 * h + 1) if 2 * h - s - i >= 0)
            emp = math.log2(rr * rc) / (4 * math.log2(N))
            cnt = math.log2(min(Rrow, N * N) * min(Rcol, N * N)) / (4 * math.log2(N))
            worst = max(worst, emp)
            worst_count = max(worst_count, cnt)
            rows.append((s, rr, rc, Rrow, Rcol, emp, cnt))
        for (s, rr, rc, Rrow, Rcol, emp, cnt) in rows:
            print(f'{h}  {N:3d}  {s:3d}  {rr:6d} {rc:6d}  {Rrow:5d} {Rcol:5d}   {emp:.3f}   {cnt:.3f}')
        print(f'h={h}: sum check {ok}; max_s empirical rho = {worst:.3f}, max_s capped-count rho = {worst_count:.3f}', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
