import math,json
from classes_lib import narrow_h, fund_trace, is_sq
from math import gcd,isqrt
def reps(d):
    sd=math.sqrt(d); red=[]
    for b in range(1 if d%2 else 2, isqrt(d)+1, 2):
        if b>=sd: break
        N=(d-b*b)//4; lo=(sd-b)/2; hi=(sd+b)/2
        for a in range(max(1,int(lo)), int(hi)+1):
            if lo<a<hi and N%a==0:
                c=-N//a
                for A,C in ((a,c),(-a,-c)):
                    if gcd(gcd(abs(A),b),abs(C))==1: red.append((A,b,C))
    S=set(red);seen=set();out=[]
    for f in red:
        if f in seen: continue
        out.append(f);g=f
        while g not in seen:
            seen.add(g);a,b,c=g;ac=abs(c);k=math.floor((sd+b)/(2*ac));bp=-b+2*ac*k
            if bp>sd: bp-=2*ac
            g=(c,bp,(bp*bp-d)//(4*c))
    return out
L=[]
for t in range(3,60):
    D=t*t-4;f=1
    while f*f<=D:
        if D%(f*f)==0:
            d=D//(f*f)
            if d%4 in (0,1) and not is_sq(d) and fund_trace(d,t,f)==t:
                for (a,b,c) in reps(d): L.append([round(2*math.acosh(t/2),6),t,d,a,b,c])
        f+=1
L.sort();json.dump(L[:40],open('forms.json','w'));print(len(L),L[:6])
