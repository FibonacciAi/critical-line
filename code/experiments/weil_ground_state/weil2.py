# Weil quadratic form from primes + Gamma only, exact closed forms. Even basis cos(a_k u) on [-L,L], a_k=(k-1/2)pi/L.
import numpy as np, json, sys, mpmath as mp
from scipy.special import psi
L=float(sys.argv[1]); N=int(sys.argv[2]); RMAX=float(sys.argv[3]) if len(sys.argv)>3 else 800
a=(np.arange(1,N+1)-0.5)*np.pi/L
def Fk(r):   # all basis transforms at points r (complex ok): F = cos(rL)*2a(-1)^{k+1}... use general formula
    r=np.asarray(r,dtype=complex)[None,:]; A=a[:,None]
    return np.sin((A-r)*L)/(A-r)+np.sin((A+r)*L)/(A+r)
# archimedean: (1/pi) Int_0^RMAX F_j F_k Re psi(1/4+ir/2) dr, Simpson on fine grid
R=np.linspace(1e-9,RMAX,int(RMAX/0.002)+1); 
if len(R)%2==0: R=np.linspace(1e-9,RMAX,len(R)+1)
h=R[1]-R[0]; w=np.full(len(R),2.0); w[1::2]=4; w[0]=w[-1]=1; w*=h/3
ps=psi(0.25+0.5j*R).real
Arch=np.zeros((N,N))
for i0 in range(0,len(R),200000):
    sl=slice(i0,i0+200000); Fr=Fk(R[sl]).real; Arch+=(Fr*(w[sl]*ps[sl]))@Fr.T
Arch/=np.pi
# tail beyond RMAX: F_k ~ 2a_k(-1)^{k+1}cos(rL)/(a_k^2-r^2) -> average cos^2=1/2; Re psi ~ log(r/2)
sg=np.array([(-1)**k for k in range(N)])
tail=np.outer(2*a*sg,2*a*sg)*0.5*float(mp.quad(lambda r: mp.log(r/2)/r**4,[RMAX,mp.inf]))/np.pi
Arch+=tail
Fi=Fk(np.array([0.5j]))[:,0].real; Pole=2*np.outer(Fi,Fi)
def G(u):    # exact autocorrelation g_jk(u)=Int phi_j(x) phi_k(x-u) dx
    lo,hi=max(-L,u-L),min(L,u+L)
    if hi<=lo: return np.zeros((N,N))
    Aj=a[:,None]; Ak=a[None,:]
    def I(al,be):
        out=np.where(np.abs(al)<1e-12,(hi-lo)*np.cos(be),0.0)
        safe=np.where(np.abs(al)<1e-12,1.0,al)
        return np.where(np.abs(al)<1e-12,out,(np.sin(safe*hi+be)-np.sin(safe*lo+be))/safe)
    return 0.5*(I(Aj-Ak,Ak*u)+I(Aj+Ak,-Ak*u))
nmax=int(np.floor(np.exp(2*L)+1e-9))
Prime=np.zeros((N,N))
for n in range(2,nmax+1):
    m=n;p=None
    for q in range(2,int(n**0.5)+1):
        if m%q==0: p=q;break
    if p is None: p=n
    while m%p==0: m//=p
    if m==1:
        gu=G(np.log(n)); Prime+=2*np.log(p)/np.sqrt(n)*(gu+gu.T)/2
Q=Pole-G(0)*np.log(np.pi)+Arch-Prime; Q=(Q+Q.T)/2
ev,V=np.linalg.eigh(Q)
Z=np.array(json.load(open('../zeta/zeros.json')))
F0=Fk(Z).real; Qz=2*F0@F0.T                       # zero side, for validation only
print(f"L={L:.4f} primes<= {nmax}, N={N}: min eig {ev[0]:.3e}, max |Q - zero side| {np.abs(Q-Qz).max():.2e}, |Q| {np.abs(Q).max():.2e}")
c=V[:,0]; rr=np.linspace(0.3,80,200000); Fm=c@Fk(rr).real
zs=[rr[i]-Fm[i]*(rr[i+1]-rr[i])/(Fm[i+1]-Fm[i]) for i in range(len(rr)-1) if Fm[i]*Fm[i+1]<0]
print("lowest state's zeros:",np.round(zs[:12],5))
print("zeta zeros          :",np.round(Z[:12],5))
json.dump({'L':L,'nmax':nmax,'N':N,'ev':ev[:8].tolist(),'zs':[float(z) for z in zs[:30]]},open(f'w_{nmax}_{N}.json','w'))
# common zeros of the near-null space: D(r) = sum over near-null states of F_i(r)^2 (normalised)
thr=float(sys.argv[4]) if len(sys.argv)>4 else 1e-9
idx=np.where(ev<thr*np.abs(ev).max())[0]
Fn=V[:,idx].T@Fk(rr).real; Fn/=np.sqrt((Fn**2).mean(1,keepdims=True)); D=(Fn**2).sum(0)
mins=[i for i in range(1,len(rr)-1) if D[i]<D[i-1] and D[i]<D[i+1] and D[i]<1e-3*np.median(D)]
cz=[]
for i in mins:  # refine by parabola
    y0,y1,y2=D[i-1],D[i],D[i+1]; d=(y0-y2)/(2*(y0-2*y1+y2)); cz.append(rr[i]+d*(rr[1]-rr[0]))
print(f"near-null states: {len(idx)}; common zeros:",np.round(cz,5))
