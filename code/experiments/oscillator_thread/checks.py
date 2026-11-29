"""Numerical checks for the oscillator thread (see NOTES.md). Exact or high-precision where possible."""
import json, math
import mpmath as mp
import numpy as np
mp.mp.dps = 30

# 1. The Fourier transform is the harmonic oscillator run for a quarter period:
#    F h_n = (-i)^n h_n for the Hermite functions h_n (eigenfunctions of H = (x^2 + p^2)/2, energy n + 1/2),
#    i.e. F = exp(-i (pi/2) (H - 1/2)). Check on a grid with the unitary FT.
x = np.linspace(-12, 12, 4097); dx = x[1] - x[0]
def hermite_fn(n):
    c = np.zeros(n + 1); c[n] = 1
    return np.polynomial.hermite.hermval(x, c) * np.exp(-x**2 / 2) / math.sqrt(2**n * math.factorial(n) * math.sqrt(math.pi))
k = x.copy()
K = np.exp(-1j * np.outer(k, x)) * dx / math.sqrt(2 * math.pi)
res1 = []
for n in range(6):
    h = hermite_fn(n); Fh = K @ h
    lam = (Fh @ h.conj()) / (h @ h.conj())
    res1.append((n, complex(np.round(lam, 6)), complex((-1j) ** n)))
print("1. Fourier eigenvalues of Hermite functions (computed, expected (-i)^n):")
for r in res1: print("   n=%d  %s  %s" % r)

# 2. Gaussian self-duality -> Jacobi theta: theta(1/t) = sqrt(t) theta(t), theta(t) = sum exp(-pi n^2 t).
def theta(t): return mp.nsum(lambda n: mp.e ** (-mp.pi * n * n * t), [-mp.inf, mp.inf])
print("2. theta(1/t) - sqrt(t) theta(t):", [mp.nstr(theta(1 / t) - mp.sqrt(t) * theta(t), 3) for t in (0.3, 1.7, 5.0)])

# 3. Riemann's functional equation from theta (the same identity, Mellin-transformed): xi(s) = xi(1-s)
xi = lambda s: s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)
print("3. xi(s) - xi(1-s) at s = 0.3+7i, 2.2-3i:", [mp.nstr(abs(xi(s) - xi(1 - s)), 3) for s in (mp.mpc(0.3, 7), mp.mpc(2.2, -3))])

# 4. Berry-Keating: semiclassical count for H = xp with cutoffs gives N(T) ~ T/2pi log(T/2pi) - T/2pi + 7/8,
#    the smooth part theta(T)/pi + 1. Compare with the actual zero count (mpmath zeros, see viz/critical-line/zeros.json).
Z = json.load(open("../../viz/critical-line/zeros.json"))
bk = lambda T: T / (2 * math.pi) * math.log(T / (2 * math.pi)) - T / (2 * math.pi) + 7 / 8
rows = []
for T in (50, 100, 500, 1000, 2000):
    n = sum(1 for g in Z if g <= T); rows.append((T, n, round(bk(T), 2), round(n - bk(T), 2)))
print("4. T, actual N(T), Berry-Keating xp count, difference (this is S(T) plus small terms):")
for r in rows: print("   ", r)

# 5. sl2 inside the Weil (oscillator) representation. With x = (a + a+)/sqrt2 and p = (a - a+)/(i sqrt2):
#    H = (x^2 + p^2)/2 = a+a + 1/2   (the oscillator: compact generator; exp(-i pi/2 (H-1/2)) is the Fourier transform)
#    D = (xp + px)/2 = -i(a^2 - a+^2)/2   (Berry-Keating's xp: the dilation, hyperbolic generator)
#    E = (x^2 - p^2)/2 = (a^2 + a+^2)/2
#    They close into sl2: [H, D] = 2i E, [D, E] = -2i H, [E, H] = 2i D (checked on truncated matrices, away from the cut).
N = 80
a = np.diag(np.sqrt(np.arange(1, N)), 1); ad = a.T
Hm = ad @ a + 0.5 * np.eye(N); Dm = -1j * (a @ a - ad @ ad) / 2; Em = (a @ a + ad @ ad) / 2
c = lambda A, B: A @ B - B @ A
m = N - 6
errs = [np.abs((c(Hm, Dm) - 2j * Em)[:m, :m]).max(), np.abs((c(Dm, Em) + 2j * Hm)[:m, :m]).max(), np.abs((c(Em, Hm) - 2j * Dm)[:m, :m]).max()]
print("5. sl2 relations [H,D]=2iE, [D,E]=-2iH, [E,H]=2iD: max errors", ["%.1e" % e for e in errs])
