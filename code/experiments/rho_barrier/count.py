"""Exact bit count of Theorem B's proof, (54)-(56): for given lambda, h = least with
p(h) >= 2^lambda, c_row(s) = ceil(log2 sum_{i=0}^{2h} p(s+i)), c_col(s) = ceil(log2 sum_i p(2h-s-i)).
rho_eff(lambda) = max_s (c_row + c_col) / (4 lambda).  Also: the same count for a
hypothetical graded space with dim V_E = exp(C E^alpha) (continuous model), and the
crossover h at which the dimension count beats the trivial N^2 cap."""
import math


def partition_numbers(n):
    p = [0] * (n + 1)
    p[0] = 1
    for m in range(1, n + 1):
        s, k = 0, 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > m:
                break
            sg = 1 if k % 2 else -1
            s += sg * p[m - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= m:
                s += sg * p[m - g2]
            k += 1
        p[m] = s
    return p


def clog2(x):
    return (x - 1).bit_length()  # ceil(log2 x) for x >= 1


if __name__ == '__main__':
    P = partition_numbers(40000)
    pref = [0]
    for v in P:
        pref.append(pref[-1] + v)

    def S(lo, hi):  # sum_{j=lo}^{hi} p(j), clipped to j>=0
        lo = max(lo, 0)
        return pref[hi + 1] - pref[lo] if hi >= lo else 0

    print('lambda   h    max_s(c_row+c_col)  rho_eff  (1/sqrt2 = 0.7071)')
    for lam in [8, 16, 32, 64, 96, 128, 160, 192]:
        h = next(k for k in range(1, 40000) if P[k] >= 2 ** lam)
        if 4 * h > 40000:
            break
        best = 0
        for s in range(-2 * h, 2 * h + 1):
            r = clog2(S(s, s + 2 * h))
            c = clog2(S(-s, 2 * h - s))
            best = max(best, r + c)
        print(f'{lam:6d} {h:6d}   {best:8d}           {best / (4 * lam):.4f}')

    # crossover: s=0 count sum_{i<=2h} p(i) vs trivial cap p(h)^2
    for h in range(1, 200):
        if S(0, 2 * h) < P[h] ** 2:
            print('first h with sum_{i<=2h} p(i) < p(h)^2:', h, 'p(h)=', P[h])
            break
    # continuous model: log2 dim V_E = C E^alpha ; rho = 2^(alpha-1)
    print('alpha  rho=2^(alpha-1)  alpha_prime=log2(1/rho)=1-alpha')
    for a in [1, 2 / 3, 1 / 2, 1 / 3, 1 / 4, 0.1]:
        rho = 2 ** (a - 1)
        print(f'{a:.3f}  {rho:.4f}  {math.log2(1 / rho):.4f}')
