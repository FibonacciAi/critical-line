# Primitive hyperbolic conjugacy classes of PSL2(Z) = closed geodesics on the modular surface.
# Classes with trace t <-> SL2(Z)-classes of forms of discriminant t^2-4 (any content f): sum_f h+((t^2-4)/f^2).
import math, json, sys
from math import gcd, isqrt
def is_sq(n): r=isqrt(n); return r*r==n
def narrow_h(d):
    sd=math.sqrt(d); red=[]
    for b in range(1 if d%2 else 2, isqrt(d)+1, 2):
        if b>=sd: break
        N=(d-b*b)//4
        lo=(sd-b)/2; hi=(sd+b)/2
        for a in range(max(1,int(lo)), int(hi)+1):
            if not (lo < a < hi): continue
            if N%a: continue
            c=-N//a
            for A,C in ((a,c),(-a,-c)):
                if gcd(gcd(abs(A),b),abs(C))==1: red.append((A,b,C))
    S=set(red); seen=set(); cyc=0
    for f in red:
        if f in seen: continue
        cyc+=1; g=f
        while g not in seen:
            seen.add(g); a,b,c=g; ac=abs(c)
            # b' = -b mod 2|c|, chosen in (sd-2|c|, sd)
            k=math.floor((sd + b)/(2*ac)); bp=-b+2*ac*k
            if bp>sd: bp-=2*ac
            ap=c; cp=(bp*bp-d)//(4*ap)
            g=(ap,bp,cp)
            assert g in S, (d,g)
    return cyc
def fund_trace(d,t,u):
    for uu in range(1,u+1):
        if u%uu: continue
        T2=d*uu*uu+4
        if is_sq(T2): return isqrt(T2)
if __name__!="__main__": pass
