import json,math,numpy as np,mpmath as mp
C=json.load(open('classes_3000.json'))
t=[c[0] for c in C]; W=[float('%.9g'%c[3]) for c in C]
rr=np.linspace(-60,60,24001); dr=rr[1]-rr[0]
psi=np.array([float(mp.re(mp.digamma(1+1j*x))) for x in rr])
grid=np.linspace(0.01,40,4000); dg=grid[1]-grid[0]
dl=np.array([float(mp.re(mp.diff(lambda z: mp.log(mp.sqrt(mp.pi)*mp.gamma(z-0.5)*mp.zeta(2*z-1)/(mp.gamma(z)*mp.zeta(2*z))),0.5+1j*x))) for x in grid])
maass=[9.53369526,12.17300832,13.77975135,14.35850951,16.13807317,16.64425920,17.73856338,18.18091783]
R0=np.round(np.arange(4,16.001,0.05),3); out={}
for sig in [0.5,0.35,0.3]:
    S=[];Z=[];M=[]
    for r0 in R0:
        H=np.exp(-(rr-r0)**2/(2*sig**2))+np.exp(-(rr+r0)**2/(2*sig**2)); g0=(sig/math.sqrt(2*math.pi))*2
        S.append(round((math.pi/3)/(4*math.pi)*(H*rr*np.tanh(math.pi*rr)).sum()*dr-g0*math.log(2)-(1/(2*math.pi))*(H*psi).sum()*dr,7))
        Hg=np.exp(-(grid-r0)**2/(2*sig**2))+np.exp(-(grid+r0)**2/(2*sig**2)); Z.append(round((1/(4*math.pi))*2*(Hg*(-dl)).sum()*dg,7))
        M.append(round(sum(math.exp(-(r0-m)**2/(2*sig**2)) for m in maass),7))
    out[str(sig)]={'smooth':S,'zeta':Z,'maass':M}
# prime geodesic count
cnt=[]
for L in np.arange(2,16.01,0.25):
    n=sum(c[2] for c in C if 2*math.acosh(c[0]/2)<=L); cnt.append([float(L),n,round(float(mp.li(math.exp(L))),2)])
forms=json.load(open('forms.json'))
json.dump({'t':t,'W':W,'r0':[float(x) for x in R0],'sig':out,'maass':maass,'count':cnt,'forms':forms},open('geo.json','w'),separators=(',',':'))
print(len(open('geo.json').read()),'bytes')
