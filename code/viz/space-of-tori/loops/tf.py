import json,math,numpy as np,mpmath as mp,sys
C=json.load(open(sys.argv[1])); sig=float(sys.argv[2])
t=np.array([c[0] for c in C],float); W=np.array([c[3] for c in C]); ell=2*np.arccosh(t/2); den=np.sqrt(t*t-4)
def geo(r0):  # hyperbolic side
    g=(sig/math.sqrt(2*math.pi))*2*np.exp(-sig**2*ell**2/2)*np.cos(r0*ell); return float((W*g/den).sum())
rr=np.linspace(-60,60,24001); dr=rr[1]-rr[0]
psi=np.array([complex(mp.digamma(1+1j*x)).real for x in rr])
def h(r0): return np.exp(-(rr-r0)**2/(2*sig**2))+np.exp(-(rr+r0)**2/(2*sig**2))
def smooth(r0):
    H=h(r0); g0=(sig/math.sqrt(2*math.pi))*2
    ident=(math.pi/3)/(4*math.pi)*(H*rr*np.tanh(math.pi*rr)).sum()*dr
    par=-g0*math.log(2)-(1/(2*math.pi))*(H*psi).sum()*dr
    return ident+par
# zeta part from phi: -phi'/phi(1/2+ir) = -d arg phi/dr
def dphi(x):
    s=0.5+1j*x; f=lambda z: mp.log(mp.sqrt(mp.pi)*mp.gamma(z-0.5)*mp.zeta(2*z-1)/(mp.gamma(z)*mp.zeta(2*z)))
    return float(mp.im(mp.diff(f,s)*1j))  # d/dr log phi = i * dlogphi/ds ; arg derivative = Im
grid=np.linspace(0.01,40,4000); dg=grid[1]-grid[0]
dl=np.array([float(mp.re(mp.diff(lambda z: mp.log(mp.sqrt(mp.pi)*mp.gamma(z-0.5)*mp.zeta(2*z-1)/(mp.gamma(z)*mp.zeta(2*z))),0.5+1j*x))) for x in grid])
# d/dr arg phi = d/dr Im log phi = Re( dlogphi/ds ) since ds = i dr  -> Im(i*L') = Re(L')
def zpart(r0):
    H=np.exp(-(grid-r0)**2/(2*sig**2))+np.exp(-(grid+r0)**2/(2*sig**2))
    return (1/(4*math.pi))*2*(H*(-dl)).sum()*dg
maass=[9.53369526,12.17300832,13.77975135,14.35850951,16.13807317,16.64425920,17.73856338,18.18091783,19.42346626,19.48471913]
out=[]
for r0 in np.arange(4,16.01,0.25):
    G=geo(r0)+smooth(r0); Z=zpart(r0); M=sum(math.exp(-(r0-m)**2/(2*sig**2)) for m in maass)
    out.append((r0,G,Z,M)); print(f"r0={r0:5.2f}  loops+smooth={G:8.4f}  zeta-part={Z:7.4f}  maass={M:7.4f}  resid={G-Z-M:8.4f}")
json.dump(out,open(f'tf_{sig}.json','w'))
