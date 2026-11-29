# Section 4 check: zeros of zeta from brute-force Gaussian lattice sums (tau = 8i, 10i), no zeta function used.
# Prints how many of the first 11 zeros (as gamma/2) appear as delay dips at each rotation angle of alpha.
# Expected: 0 deg 2/11, 30 deg 4/11 (+3 false), 45 deg 7/11 (+1), 60/70/78/83 deg 11/11.
import numpy as np, mpmath as mp
g=np.array([float(mp.zetazero(k).imag)/2 for k in range(1,12)])
def theta1(t):
    nmax=int(np.sqrt(45/(np.pi*t.real.min())))+2; n=np.arange(-nmax,nmax+1); n2=(n*n).astype(float)
    out=np.empty(len(t),complex)
    for i in range(0,len(t),2000): out[i:i+2000]=np.exp(-np.pi*np.outer(t[i:i+2000],n2)).sum(1)
    return out
def Lam(y,s,th,N):
    umax=np.log(40*y/(np.pi*max(np.cos(th),1e-9)));u=np.linspace(0,umax,N);h=u[1]-u[0];R=np.exp(u)
    w=np.full(N,h);w[0]=w[-1]=h/2;a0=np.exp(1j*th);res=0
    al1=R*np.exp(1j*th);al2=R*np.exp(-1j*th)
    g1=(theta1(al1*y)*theta1(al1/y)-1)*al1*w;g2=(theta1(al2*y)*theta1(al2/y)-1)*al2*w
    E1=np.exp(np.outer(s-1,np.log(al1)));E2=np.exp(np.outer(-s,np.log(al2)))
    return E1@g1+E2@g2-a0**s/s+a0**(s-1)/(s-1)
r=np.linspace(0.5,27,1300);s=0.5+1j*r
for deg in [0,30,45,60,70,78,83]:
    th=np.radians(deg);y1,y2=8.0,10.0
    L1,L2=Lam(y1,s,th,20000),Lam(y2,s,th,20000)
    A=(L1*y2**(1-s)-L2*y1**(1-s))/(y1**s*y2**(1-s)-y2**s*y1**(1-s));B=(L1-A*y1**s)/y1**(1-s)
    d=np.gradient(np.unwrap(np.angle(B/A)),r)
    idx=[i for i in range(1,len(r)-1) if d[i]<d[i-1] and d[i]<d[i+1] and d[i]<-4]
    dips=r[idx]; hit=sum(1 for x in g if len(dips) and np.abs(dips-x).min()<0.05); false=sum(1 for x in dips if np.abs(g-x).min()>0.05)
    print(f"{deg:3d} deg: heard {hit}/11, false dips {false}, | |phi|-1 | max {abs(abs(B/A)-1).max():.1e}")
