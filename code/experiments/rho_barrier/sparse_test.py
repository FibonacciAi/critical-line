"""Test sub-Fock spaces Q[t_k : k in S] against Lemma 9 (a),(b),(c) and a
Lemma-10-type nondegenerate pairing."""
from check_lemmas import check, pairing_rank
from fock import Fock

N = 40
SETS = {
    'squares': frozenset(k * k for k in range(1, 8)),
    'powers2': frozenset(2 ** k for k in range(0, 7)),
    'odd': frozenset(range(1, N, 2)),
    'even': frozenset(range(2, N, 2)),
    'first3': frozenset({1, 2, 3}),
    'all_but_2': frozenset(set(range(1, N)) - {2}),
}

HMAX, EMAX = 4, 4
for name, S in SETS.items():
    for project in (False, True):
        for lab in ('all', 'S'):
            F = Fock(S, project=project)
            lp = None if lab == 'all' else S
            res = check(F, S, name, HMAX, EMAX, label_parts=lp)
            mode = 'project(i)' if project else 'restrict(ii)'
            summ = {k: f'h={v[0]},E={v[1]},a={v[2]},b={v[3]},y={v[4]}' for k, v in res.items()}
            ranks = [pairing_rank(F, S, h, lp) for h in range(1, HMAX + 1)]
            print(f'{name:9s} {mode:12s} labels={lab:3s} first failures: {summ or "none"}')
            print(f'{"":9s} pairing (rank, dim V^S_h, #labels) h=1..{HMAX}: {ranks}')
