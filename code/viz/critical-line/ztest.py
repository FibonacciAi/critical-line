import mpmath, json, subprocess, random, cmath, math
mpmath.mp.dps=30
random.seed(3)
pts=[(0.5,14.134725),(2,0),(-3.5,2.2),(0.3,100.7),(-10,37),(0.9,555.5),(-25,8),(0.5,1419.42),(1.7,-60),(-1.5,1999.0),(0.05,250),(-40,-120)]
pts+= [(random.uniform(-30,30),random.uniform(-2000,2000)) for _ in range(300)]
js="const z=require('./zcore.js');const P=%s;console.log(JSON.stringify(P.map(p=>z.logzeta(p))))"%json.dumps(pts)
out=json.loads(subprocess.check_output(['node','-e',js],cwd='.'))
worst_mag=0;worst_arg=0;bad=[]
for (s,(lr,th)) in zip(pts,out):
    v=mpmath.zeta(mpmath.mpc(*s))
    if abs(v)==0: continue
    em=abs(float(mpmath.log(abs(v)))-lr); d=(float(mpmath.arg(v))-th+math.pi)%(2*math.pi)-math.pi
    rel=abs(math.expm1(em)) if em<50 else float('inf')
    worst_mag=max(worst_mag,em); worst_arg=max(worst_arg,abs(d))
    if em>1e-6 or abs(d)>1e-6: bad.append((s,em,d))
print('points',len(pts),'max |dln|zeta||',worst_mag,'max |darg|',worst_arg,'bad',len(bad)); print(bad[:5])
zs="const z=require('./zcore.js');console.log(JSON.stringify([14.134725141734693,21.022039638771555,25.010857580145688,1419.422480946].map(t=>[z.hardyZ(t-1e-3),z.hardyZ(t+1e-3)])))"
print('Z sign change at zeros',subprocess.check_output(['node','-e',zs],cwd='.').decode())
