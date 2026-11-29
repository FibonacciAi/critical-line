import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, mpmath as mp, warnings, json; warnings.filterwarnings("ignore")
from fem import mesh, assemble
Y=3.0; P,T=mesh(0.04,Y); K,mass,W=assemble(P,T)
top=np.where(np.abs(P[:,1]-Y)<1e-9)[0]; keep=np.setdiff1d(np.arange(len(P)),top)
idx=np.zeros(len(P),int); idx[keep]=np.arange(len(keep)); bus=len(keep); idx[top]=bus; n=bus+1
E=[(idx[i],idx[j],w) for (i,j),w in W.items() if idx[i]!=idx[j]]
Mr=np.zeros(n); np.add.at(Mr,idx,mass)
G=[float(mp.zetazero(k).imag)/2 for k in range(1,5)]
def build(E,M):
    I=[];J=[];V=[]
    for i,j,w in E: I+=[i,j,i,j];J+=[j,i,i,j];V+=[-w,-w,w,w]
    return sp.csr_matrix((V,(I,J)),shape=(n,n)).tocsc(),M
def Yin(Kc,M,lam):  # admittance at bus: Schur complement
    A=(Kc-lam*sp.diags(M)).tocsc(); e=np.zeros(n);e[bus]=1
    x=spl.spsolve(A,e); return 1/x[bus]
def phi_from_Y(Yb,r):
    s=0.5+1j*r; return (0.5*s*Y**(s-1)-Yb*Y**s)/(Yb*Y**(1-s)-0.5*(1-s)*Y**(-s))
def dips(E,M,rs):
    Kc,_=build(E,M); ph=np.array([phi_from_Y(Yin(Kc,M,0.25+r*r),r) for r in rs]); d=np.gradient(np.unwrap(np.angle(ph)),rs)
    return [rs[i] for i in range(1,len(rs)-1) if d[i]<d[i-1] and d[i]<d[i+1] and d[i]<-3], ph
rs=np.linspace(5,16,1101)
base,ph0=dips(E,Mr,rs); print("ideal (admittance readout):",np.round(base,3)," |phi| dev",abs(abs(ph0)-1).max())
# prune negligible inductors (w small -> huge L, effectively open)
for thr in [0.02,0.05]:
    Ep=[e for e in E if e[2]>thr]; print(f"prune w<{thr}: {len(E)-len(Ep)} edges removed ->",np.round(dips(Ep,Mr,rs)[0],3))
E=[e for e in E if e[2]>0.02]
rng=np.random.default_rng(7); res={}
for tol in [0.01,0.02,0.05]:
    errs=[]
    for trial in range(12):
        Ep=[(i,j,w*(1+tol*rng.standard_normal())) for i,j,w in E]; Mp=Mr*(1+tol*rng.standard_normal(n))
        dd,_=dips(Ep,Mp,rs)
        e=[min([abs(x-g) for x in dd]+[9]) for g in G]; errs.append(e)
    errs=np.array(errs); res[tol]=errs.tolist()
    print(f"tolerance {tol*100:.0f}% (12 boards): worst dip shift per zero {np.round(errs.max(0),3)}, mean {np.round(errs.mean(0),3)}")
L0=1e-6; C0=(0.25+G[0]**2)/((2*np.pi*10e6)**2*L0)
ws=np.array([e[2] for e in E]); print(f"parts: {n} capacitors {Mr[Mr>0].min()*C0*1e12:.1f}-{Mr.max()*C0*1e12:.0f} pF (median {np.median(Mr)*C0*1e12:.1f}), {len(E)} inductors {L0/ws.max()*1e6:.3f}-{L0/ws.min()*1e6:.1f} uH (median {np.median(L0/ws)*1e6:.2f})")
json.dump({'tol':res},open('tol.json','w'))
