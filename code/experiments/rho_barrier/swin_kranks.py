"""True ranks of the correction operators K_j = zero mode of a_(j) b (NOTES §5.3).
Checks the pattern  rank_row(K_j) = rank_col(K_j) = N * (N - p(h-1-j))   (N = p(h), j != 2h-2)
and probes combinations (random integer combinations, and the corrections
L^(r)(p) = sum_j C(p,j) K_{r+j} of the Borcherds-shortened pieces).
Usage: python3 swin_kranks.py hmax [ncomb]"""
import sys
import random
import time
from swin_ops import Ops, lin
from swin import rank_fast, pnum
from fock import gbinom

hmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
ncomb = int(sys.argv[2]) if len(sys.argv) > 2 else 6
rnd = random.Random(2026)
for h in range(4, hmax + 1):
    t0 = time.time()
    O = Ops(h)
    N, H, S = O.N, 2 * h, O.N ** 4
    Ks = {j: O.K(j) for j in range(H)}
    line, ok = [], True
    for j in range(H):
        rr = rank_fast(O.row_flat(Ks[j]))
        rc = rank_fast(O.col_flat(Ks[j]))
        pred = 0 if j == H - 2 else N * (N - pnum(h - 1 - j))
        ok &= (rr == pred and rc == pred)
        line.append(f'K{j}:{rr}/{rc}(pred {pred})')
    print(f'h={h} N={N} [{time.time()-t0:.0f}s] ' + ' '.join(line))
    print(f'   formula rank = N*(N - p(h-1-j)) holds for all j: {ok};  min over j of rank/N^2 = '
          f'{min(N * (N - pnum(h - 1 - j)) for j in range(H) if j != H - 2) / N**2:.3f}')
    # random combinations
    mins = []
    for t in range(ncomb):
        c = {j: rnd.randint(-5, 5) for j in range(H) if j != H - 2}
        T = lin([(c[j], Ks[j]) for j in c], S)
        mins.append((rank_fast(O.row_flat(T)), rank_fast(O.col_flat(T))))
    # pairs of the two highest-weight ones, small coefficient ratios
    pairs = []
    for a in range(-3, 4):
        T = lin([(1, Ks[0]), (a, Ks[1])], S)
        pairs.append(rank_fast(O.row_flat(T)))
    # corrections of shortened pieces (central positions)
    corr = []
    for r in range(0, H - 1, 2):
        for p in range(0, H - r):
            L = lin([(gbinom(p, j), Ks[r + j]) for j in range(H - r)], S)
            if any(L):
                corr.append((r, p, rank_fast(O.row_flat(L)), rank_fast(O.col_flat(L))))
    mc = min(min(a, b) for _, _, a, b in corr)
    print(f'   random combos (row/col): {mins};  K0 + a K1, a=-3..3 (row): {pairs}')
    print(f'   corrections L^(r)(p), r even, 0<=p<2h-r: min rank {mc} = {mc / N**2:.3f} N^2 '
          f'(lowest-rank ones: {sorted(corr, key=lambda t: min(t[2], t[3]))[:4]})', flush=True)
