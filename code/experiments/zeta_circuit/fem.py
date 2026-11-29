# Even sector of the modular surface: triangle 0<=x<=1/2, |z|>=1, y<=Y, Neumann on sides (free in FEM).
# Top row tied to one bus node (kills x-modes n>=1, error ~e^{-2 pi Y}); horn = exact DtN for the zero mode.
# P1 stiffness is a weighted graph Laplacian (inductors), lumped mass = node capacitors: an LC network.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, mpmath as mp, json, sys
from scipy.spatial import Delaunay
def mesh(h,Y=3.0):
    P=[]
    th=np.pi/3
    while th<np.pi/2-1e-9: P.append((np.cos(th),np.sin(th))); th+=h*np.sin(th)
    P.append((0.0,1.0))
    y=0.86
    while y<Y-1e-9:
        n=max(2,int(np.ceil(0.5/(h*y))))
        for x in np.linspace(0,0.5,n+1):
            if x*x+y*y>=(1+0.45*h*y)**2: P.append((x,y))
        y*=np.exp(h*np.sqrt(3)/2)
    n=max(2,int(np.ceil(0.5/(h*Y))))
    for x in np.linspace(0,0.5,n+1): P.append((x,Y))
    P=np.unique(np.round(np.array(P),12),axis=0)
    T=Delaunay(P).simplices
    c=P[T].mean(1); T=T[(c**2).sum(1)>=1.0]
    return P,T
def assemble(P,T):
    N=len(P); I=[];J=[];V=[]; mass=np.zeros(N); W={}
    for t in T:
        p=P[t]; A=0.5*abs(np.cross(p[1]-p[0],p[2]-p[0]))
        for k in range(3):
            i,j,o=t[k],t[(k+1)%3],t[(k+2)%3]
            u=P[i]-P[o]; v=P[j]-P[o]; cot=np.dot(u,v)/abs(np.cross(u,v))
            key=(min(i,j),max(i,j)); W[key]=W.get(key,0)+0.5*cot
        for k in range(3): mass[t[k]]+=A/3/P[t[k],1]**2
    for (i,j),w in W.items(): I+= [i,j,i,j]; J+=[j,i,i,j]; V+=[-w,-w,w,w]
    K=sp.csr_matrix((V,(I,J)),shape=(N,N))
    return K,mass,W
def reduce_bus(P,K,mass,Y):
    top=np.where(np.abs(P[:,1]-Y)<1e-9)[0]; keep=np.setdiff1d(np.arange(len(P)),top)
    idx=np.zeros(len(P),int); idx[keep]=np.arange(len(keep)); bus=len(keep); idx[top]=bus
    R=sp.csr_matrix((np.ones(len(P)),(np.arange(len(P)),idx)),shape=(len(P),bus+1))
    return (R.T@K@R).tocsc(), R.T@mass, bus
def phi_fem(Kr,Mr,bus,Y,rs,Q=None):
    out=[]; n=Kr.shape[0]; e=np.zeros(n,complex); e[bus]=1
    for r in rs:
        s=0.5+1j*r; lam=0.25+r*r
        Md=Mr*(1-1j/Q) if Q else Mr
        A=(Kr-lam*sp.diags(Md)).astype(complex).tolil(); A[bus,bus]-=0.5*(1-s)/Y
        U=spl.spsolve(A.tocsc(),0.5*(2*s-1)*Y**(s-1)*e)[bus]
        out.append((U-Y**s)/Y**(1-s))
    return np.array(out)
def phi_true(r):
    s=0.5+1j*r; return complex(mp.sqrt(mp.pi)*mp.gamma(s-0.5)*mp.zeta(2*s-1)/(mp.gamma(s)*mp.zeta(2*s)))
if __name__=="__main__":
    Y=3.0; rs=np.linspace(1,14,1301)
    G=[float(mp.zetazero(k).imag)/2 for k in range(1,4)]
    pt=np.array([phi_true(r) for r in rs]); dt=np.gradient(np.unwrap(np.angle(pt)),rs)
    res={}
    for h in [0.4,0.3,0.22,0.16,0.11,0.08,0.055]:
        P,T=mesh(h,Y); K,mass,W=assemble(P,T); Kr,Mr,bus=reduce_bus(P,K,mass,Y)
        neg=sum(1 for w in W.values() if w<-1e-12)
        ph=phi_fem(Kr,Mr,bus,Y,rs); d=np.gradient(np.unwrap(np.angle(ph)),rs)
        dips=[rs[i] for i in range(1,len(rs)-1) if d[i]<d[i-1] and d[i]<d[i+1] and d[i]<-3]
        err=[min([abs(x-g) for x in dips]+[9]) for g in G]
        print(f"h={h:5.3f} nodes={Kr.shape[0]:5d} edges={len(W):5d} neg-edges={neg} | |phi|-1 max {abs(abs(ph)-1).max():.1e} | dip errors vs gamma/2 (first 3): {np.round(err,3)} | all dips {np.round(dips,2)}")
        res[h]=dict(n=int(Kr.shape[0]),dips=[float(x) for x in dips])
    json.dump(res,open('sweep.json','w'))
