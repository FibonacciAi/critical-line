"""For restricted S, count how many (a,b,y,s) violate Lemma 9(a) and 9(c) at E = h only
(the only E that Theorem B uses), and print the h=1,E=0 locality defect for a=b=t_1."""
from fock import Fock, partitions, Qs_apply, pairing
SETS = {'squares': frozenset(k*k for k in range(1, 8)), 'powers2': frozenset(2**k for k in range(7)),
        'odd': frozenset(range(1, 40, 2))}
for name, S in SETS.items():
    F = Fock(S)
    for h in range(1, 5):
        bs = partitions(h, S); As = [m for hp in range(h+1) for m in partitions(hp, S)]
        n9a = n9c = tot = 0
        for a in As:
            for b in bs:
                c = pairing(F, {a: 1}, {b: 1}, h)
                for y in partitions(h, S):
                    acc = {}
                    for s in range(-2*h-2, 2*h+3):
                        q = Qs_apply(F, {a: 1}, {b: 1}, h, s, {y: 1})
                        tot += 1
                        if q != Qs_apply(F, {a: 1}, {b: 1}, h, s, {y: 1}, swapped=True): n9a += 1
                        for m, v in q.items(): acc[m] = acc.get(m, 0) + v
                    acc = {m: v for m, v in acc.items() if v}
                    if acc != ({y: c} if c else {}): n9c += 1
        print(f'{name:8s} h={h} E=h: 9a violated in {n9a}/{tot} (a,b,y,s); 9c violated for {n9c} (a,b,y) triples')
    F = Fock(S)
    print('   Q_s(t1,t1) on V_0, s=-6..2:', [Qs_apply(F, {(1,): 1}, {(1,): 1}, 1, s, {(): 1}).get((), 0) for s in range(-6, 3)])
