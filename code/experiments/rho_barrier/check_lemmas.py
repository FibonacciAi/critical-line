"""Check Lemma 9 (a),(b),(c) and Lemma 10 for the full Fock space and for
restricted mode sets S.  Usage: python3 check_lemmas.py [hmax] [Emax]"""
import sys
from fock import Fock, partitions, Qs_apply, pairing, lemma10_labels
from fractions import Fraction
import sympy

hmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
Emax = int(sys.argv[2]) if len(sys.argv) > 2 else 3


def check(F, S, label, hmax, Emax, label_parts=None):
    """Return list of (property, h, E, details) failures; stops at first failure per property."""
    first = {}
    for h in range(1, hmax + 1):
        bs = partitions(h, S)
        if not bs:
            continue
        # labels a: homogeneous monomials of weight h' <= h with parts in label_parts
        As = [m for hp in range(0, h + 1) for m in partitions(hp, label_parts)]
        for E in range(0, Emax + 1):
            ys = partitions(E, S)
            for a in As:
                for b in bs:
                    ap, bp = {a: 1}, {b: 1}
                    c = pairing(F, ap, bp, h)
                    for y in ys:
                        f = {y: 1}
                        tot = {}
                        for s in range(-(E + h) - 3, E + h + 4):
                            q = Qs_apply(F, ap, bp, h, s, f)
                            qsw = Qs_apply(F, ap, bp, h, s, f, swapped=True)
                            if q != qsw and '9a' not in first:
                                first['9a'] = (h, E, a, b, y, s, q, qsw)
                            if abs(s) > E + h and q and '9b' not in first:
                                first['9b'] = (h, E, a, b, y, s, q)
                            for m, v in q.items():
                                tot[m] = tot.get(m, 0) + v
                        tot = {m: v for m, v in tot.items() if v}
                        want = {y: c} if c else {}
                        if tot != want and '9c' not in first:
                            first['9c'] = (h, E, a, b, y, tot, want)
    return first


def pairing_rank(F, S, h, label_parts=None):
    bs = partitions(h, S)
    As = [m for hp in range(0, h + 1) for m in partitions(hp, label_parts)]
    M = sympy.Matrix([[pairing(F, {a: 1}, {b: 1}, h) for b in bs] for a in As])
    return M.rank(), len(bs), len(As)


if __name__ == '__main__':
    F = Fock()
    print('== full Fock space ==')
    res = check(F, None, 'full', hmax, Emax)
    print('failures:', {k: v[:6] for k, v in res.items()} or 'none')
    for h in range(1, hmax + 2):
        labs = lemma10_labels(h)
        ok = all(pairing(F, a, b2, h) == (__import__('math').factorial(h) if mu == nu else 0)
                 for mu, a, _ in labs for nu, _, b2 in labs)
        print(f'Lemma 10 h={h}: {ok}')
