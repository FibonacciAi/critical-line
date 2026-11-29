# Export the modular-surface circuit as a SPICE netlist (zero #1 at 1 MHz), run ngspice, read off phi from the port admittance.
import numpy as np, mpmath as mp, subprocess, warnings, json; warnings.filterwarnings("ignore")
from fem import mesh, assemble
Y=3.0; P,T=mesh(0.04,Y); K,mass,W=assemble(P,T)
top=np.where(np.abs(P[:,1]-Y)<1e-9)[0]; keep=np.setdiff1d(np.arange(len(P)),top)
idx=np.zeros(len(P),int); idx[keep]=np.arange(len(keep)); bus=len(keep); idx[top]=bus; n=bus+1
Mr=np.zeros(n); np.add.at(Mr,idx,mass)
Wr={}
for (i,j),w in W.items():
    a,b=idx[i],idx[j]
    if a!=b: k=(min(a,b),max(a,b)); Wr[k]=Wr.get(k,0)+w
E=[(i,j,w) for (i,j),w in Wr.items() if w>0.02]
G=[float(mp.zetazero(k).imag)/2 for k in range(1,6)]
L0=1e-6; f1=1e6; C0=(0.25+G[0]**2)/((2*np.pi*f1)**2*L0)
name=lambda i:"bus" if i==bus else f"n{i}"
lines=["* Modular surface SL2(Z)\\H, even sector, as an LC network. Port 'bus' = the cusp at height Y=3.",
       f"* {n} capacitors to ground, {len(E)} inductors. Zeta zero k shows as a group-delay dip of phi at f = sqrt(1/4+(gamma_k/2)^2)/(2 pi sqrt(L0 C0)), L0={L0}, C0={C0:.6e}",
       "Iport 0 bus AC 1"]
for i in range(n): lines.append(f"C{i} {name(i)} 0 {Mr[i]*C0:.6e}")
for k,(i,j,w) in enumerate(E): lines.append(f"L{k} {name(i)} {name(j)} {L0/w:.6e}")
fmin,fmax=np.sqrt(0.25+5**2)/(2*np.pi*np.sqrt(L0*C0)),np.sqrt(0.25+16**2)/(2*np.pi*np.sqrt(L0*C0))
lines+=[f".ac lin 2201 {fmin:.6e} {fmax:.6e}",".control","run","wrdata spice_out.txt v(bus)","quit",".endc",".end"]
open("modular_surface.cir","w").write("\n".join(lines)+"\n")
print(subprocess.run(["ngspice","-b","modular_surface.cir"],capture_output=True,text=True).stdout[-300:])
D=np.loadtxt("spice_out.txt"); f=D[:,0]; V=D[:,1]+1j*D[:,2]
om=2*np.pi*f; Yphys=1/V; Yn=1j*om*L0*Yphys; lam=om**2*L0*C0; r=np.sqrt(lam-0.25); s=0.5+1j*r
phi=(0.5*s*Y**(s-1)-Yn*Y**s)/(Yn*Y**(1-s)-0.5*(1-s)*Y**(-s))
d=np.gradient(np.unwrap(np.angle(phi)),r)
dips=[i for i in range(1,len(r)-1) if d[i]<d[i-1] and d[i]<d[i+1] and d[i]<-3]
print("|phi| from SPICE: min %.6f max %.6f"%(abs(phi).min(),abs(phi).max()))
print("SPICE dips at r =",np.round(r[dips],3)," f(MHz) =",np.round(f[dips]/1e6,4)," depths",np.round(d[dips],1))
print("gamma/2        =",np.round(G[:4],3))
json.dump({'f':f.tolist(),'r':r.tolist(),'delay':d.tolist(),'G':G},open('spice.json','w'))
