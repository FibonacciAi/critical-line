# Physical design: 50-ohm impedance scale, E-series part values, lossy inductors, ngspice check, BOM, board geometry.
import numpy as np, mpmath as mp, subprocess, warnings, json, csv; warnings.filterwarnings("ignore")
from fem import mesh, assemble
Y=3.0; P,T=mesh(0.04,Y); K,mass,W=assemble(P,T)
top=np.where(np.abs(P[:,1]-Y)<1e-9)[0]; keep=np.setdiff1d(np.arange(len(P)),top)
idx=np.zeros(len(P),int); idx[keep]=np.arange(len(keep)); bus=len(keep); idx[top]=bus; n=bus+1
Mr=np.zeros(n); np.add.at(Mr,idx,mass); pos=np.zeros((n,2)); pos[idx[keep]]=P[keep]; pos[bus]=(0.25,Y)
Wr={}
for (i,j),w in W.items():
    a,b=idx[i],idx[j]
    if a!=b: k=(min(a,b),max(a,b)); Wr[k]=Wr.get(k,0)+w
E=[(i,j,w) for (i,j),w in Wr.items() if w>0.02]
G=[float(mp.zetazero(k).imag)/2 for k in range(1,6)]
E24=[1.0,1.1,1.2,1.3,1.5,1.6,1.8,2.0,2.2,2.4,2.7,3.0,3.3,3.6,3.9,4.3,4.7,5.1,5.6,6.2,6.8,7.5,8.2,9.1]
E96=[round(10**(k/96),2) for k in range(96)]
def snap(v,S):
    e=np.floor(np.log10(v)); m=v/10**e; c=min(S+[10.0],key=lambda s:abs(np.log(m/s))); return c*10**e
def run(L0,C0,Lser,Cser,Qind,tag):
    f1=1e6; name=lambda i:"bus" if i==bus else f"n{i}"
    lines=["* zeta circuit","Iport 0 bus AC 1"]
    for i in range(n): lines.append(f"C{i} {name(i)} 0 {snap(Mr[i]*C0,Cser) if Cser else Mr[i]*C0:.6e}")
    for k,(i,j,w) in enumerate(E):
        L=snap(L0/w,Lser) if Lser else L0/w
        if Qind: lines+= [f"L{k} {name(i)} m{k} {L:.6e}", f"R{k} m{k} {name(j)} {2*np.pi*1.5e6*L/Qind:.6e}"]
        else: lines.append(f"L{k} {name(i)} {name(j)} {L:.6e}")
    fmin,fmax=np.sqrt(0.25+5**2)/(2*np.pi*np.sqrt(L0*C0)),np.sqrt(0.25+16**2)/(2*np.pi*np.sqrt(L0*C0))
    lines+=[f".ac lin 551 {fmin:.6e} {fmax:.6e}",".control","run",f"wrdata sp_{tag}.txt v(bus)","quit",".endc",".end"]
    open(f"{tag}.cir","w").write("\n".join(lines)+"\n"); subprocess.run(["ngspice","-b",f"{tag}.cir"],capture_output=True)
    D=np.loadtxt(f"sp_{tag}.txt"); f=D[:,0]; V=D[:,1]+1j*D[:,2]; om=2*np.pi*f
    Yn=1j*om*L0/V; lam=om**2*L0*C0; r=np.sqrt(lam-0.25); s=0.5+1j*r
    phi=(0.5*s*Y**(s-1)-Yn*Y**s)/(Yn*Y**(1-s)-0.5*(1-s)*Y**(-s)); d=np.gradient(np.unwrap(np.angle(phi)),r)
    dips=[i for i in range(1,len(r)-1) if d[i]<d[i-1] and d[i]<d[i+1] and d[i]<-3]
    return f,r,d,abs(V),dips
# impedance scale: choose L0 so the port impedance sits near 50 ohm
L0=1e-6; C0=(0.25+G[0]**2)/((2*np.pi*1e6)**2*L0)
k=8.9; L0*=k; C0/=k
print(f"impedance scale x{k:.1f}: L0={L0*1e6:.2f} uH, C0={C0*1e9:.2f} nF")
out={}
for tag,Ls,Cs,Q in [("ideal",None,None,None),("E96_1pct",E96,E96,None),("E24_5pct",E24,E24,None),("E24_Q30",E24,E24,30),("E24_Q15",E24,E24,15)]:
    f,r,d,Z,dp=run(L0,C0,Ls,Cs,Q,tag)
    print(f"{tag:10s}: dips f(MHz) {np.round(f[dp]/1e6,4)}  r {np.round(r[dp],3)}  depth {np.round(d[dp],1)}  |Z| median {np.median(Z):.0f} ohm (range {Z.min():.1f}-{Z.max():.0f})")
    out[tag]={'f':f[::1].tolist(),'r':r[::1].tolist(),'d':d[::1].tolist()}
print("gamma/2:",np.round(G[:4],3))
# BOM (E24)
Cv=[snap(Mr[i]*C0,E24) for i in range(n)]; Lv=[snap(L0/w,E24) for _,_,w in E]
from collections import Counter
cc=Counter(Cv); lc=Counter(Lv)
with open("bom.csv","w",newline="") as fh:
    wr=csv.writer(fh); wr.writerow(["ref","type","value","node_a","node_b"])
    for i in range(n): wr.writerow([f"C{i}","capacitor (C0G, 5%)",f"{Cv[i]*1e12:.0f} pF","bus" if i==bus else f"n{i}","GND"])
    for k,(i,j,w) in enumerate(E): wr.writerow([f"L{k}","inductor (5%)",f"{Lv[k]*1e6:.3g} uH","bus" if i==bus else f"n{i}","bus" if j==bus else f"n{j}"])
print(f"BOM: {n} capacitors in {len(cc)} distinct E24 values ({min(Cv)*1e12:.0f} pF - {max(Cv)*1e9:.2f} nF); {len(E)} inductors in {len(lc)} values ({min(Lv)*1e6:.2f} - {max(Lv)*1e6:.0f} uH)")
json.dump({'spice':out,'G':G,'pos':pos.tolist(),'edges':[[int(i),int(j),float(w)] for i,j,w in E],'bus':int(bus),'top':P[top].tolist(),'L0':L0,'C0':C0,'Cv':Cv,'Lv':Lv},open('design.json','w'))
