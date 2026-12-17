"""Checks of 2026-12-07 on the "same tension, different noise" framing (rough).

    python3 framing_check_2026-12-07.py

Part 1: pooled growth law per condition and droplet kind, with cuts in the radius, per step and per
unit of physical time; rough rate laws ln J = c - B / (g* - g) from the quench summaries and the
noise strength implied by B = pi D^2 / (noise s).
Part 2: the same fits with the reversal point held at the absorbing-droplet value, and with the
reversal point and the slope both held, so that only the curvature coefficient is free.
Source of Section 0 of reports/unified_direction_2026-12-06.md.
"""
import json, math, collections, numpy as np
A='/home/mo2273/Desktop/dn/campaign/final/analysis/'
def load(files, kind, rmin=200, rmax=1e9):
    dr=[]
    for f in files:
        d=json.load(open(A+f))
        for x in d['droplets']:
            if x.get('kind','absorbing')==kind and 'dAdt' in x and rmin<=x['R_mean']<rmax:
                dr.append((x['name'],float(x['q']),x['R_mean'],x['dAdt']/(2*math.pi)))
    return dr
def fit(dr,sign):
    g=np.array([x[1] for x in dr]); R=np.array([x[2] for x in dr]); y=np.array([x[3] for x in dr])
    g0=g.mean()
    M=np.stack([sign*R,-sign*(g-g0)*R,-np.ones_like(R)],axis=1)
    c,*_=np.linalg.lstsq(M,y,rcond=None)
    return c[1], g0+c[0]/c[1], c[2]
def boot(dr,sign,n=600):
    names=sorted({x[0] for x in dr}); by=collections.defaultdict(list)
    for x in dr: by[x[0]].append(x)
    rng=np.random.default_rng(3); out=[]
    for _ in range(n):
        pick=rng.choice(len(names),len(names)); out.append(fit([x for i in pick for x in by[names[i]]],sign))
    return np.percentile(np.array(out),[16,84],axis=0)
conds={'r1':(['h2_drop_summary.json','h2_drop16_summary.json'],1.0),'r075':(['lad_r075_summary.json'],0.75),
       'p09':(['lad_p09_summary.json','ladact2_p09_summary.json'],1.0),'eta':(['lad_eta_summary.json'],1.0)}
res={}
for lab,(files,r) in conds.items():
    for kind,sign in [('absorbing',1.0),('active',-1.0)]:
        for rlo,rhi in [(200,1e9),(200,600),(600,1e9),(400,1e9)]:
            dr=load(files,kind,rlo,rhi)
            if len(dr)<25: continue
            s,gs,D=fit(dr,sign); lo,hi=boot(dr,sign)
            res[(lab,kind,rlo,rhi)]=(s,gs,D)
            print(f'{lab:5s} {kind:9s} R in [{rlo:.0f},{rhi:.0e}) n={len(dr):3d}  per step: s={s:6.2f} g*={gs:.7f} D={D:.3f} [{lo[2]:.3f},{hi[2]:.3f}]   per phys time: s={s/r:6.2f} [{lo[0]/r:.2f},{hi[0]/r:.2f}] D={D/r:.3f} [{lo[2]/r:.3f},{hi[2]/r:.3f}]  D/s={D/s:.5f}')
# rough rate laws
print()
gst={'r1':0.0459406,'r075':0.0434938,'p09':0.0120209,'eta':0.0128490}
qn={'r1':'h1_quench_summary.json','r075':'qn_r075_summary.json','p09':'qn_p09_summary.json','eta':'qn_eta_summary.json'}
for lab,f in qn.items():
    d=json.load(open(A+f))
    for thr in ['300','500']:
        X=[];Y=[];W=[]
        for x in d:
            rt=x.get('rates',{}).get(thr)
            if not rt or rt['rate']<=0 or rt['n_max']<4: continue
            q=float(x['q'])
            if lab=='r1' and q>0.045891: continue
            X.append(1/(gst[lab]-q)); Y.append(math.log(rt['rate'])); W.append(math.sqrt(rt['n_max']))
        X=np.array(X);Y=np.array(Y);W=np.array(W)
        if len(X)<4: print(lab,thr,'too few',len(X)); continue
        M=np.stack([np.ones_like(X),-X],axis=1)
        c,*_=np.linalg.lstsq(M*W[:,None],Y*W,rcond=None)
        cov=np.linalg.inv((M*W[:,None]).T@(M*W[:,None]))
        chi2=float((((Y-M@c)*W)**2).sum())
        B=c[1]; eB=math.sqrt(cov[1,1])
        # sensitivity to g*: shift by +-2e-6
        Bs=[]
        for dg in (-3e-6,3e-6):
            X2=np.array([1/(1/x+dg) for x in X]); M2=np.stack([np.ones_like(X2),-X2],axis=1)
            c2,*_=np.linalg.lstsq(M2*W[:,None],Y*W,rcond=None); Bs.append(c2[1])
        s,_,D=res[(lab,'absorbing',200,1e9)]; r=conds[lab][1]
        Da=res.get((lab,'active',200,1e9),(None,None,None))[2]
        g=math.pi*D*D/(B*s)
        print(f'{lab:5s} thr {thr}: n={len(X):2d} rates, dq range {1/X.max():.2e}..{1/X.min():.2e}  B={B:.3e} +- {eB:.1e} (g* -+3e-6: {Bs[0]:.2e}, {Bs[1]:.2e}) chi2={chi2:.1f}/{len(X)-2}   implied g=pi D^2/(B s): per step {g:.1f}, per phys time {g/r:.1f};  with active D: {math.pi*Da*Da/(B*s)/r if Da else float("nan"):.1f};  B s/D^2={B*s/D/D:.3f}  B/D^2={B/D/D:.4f}')


# ---- part 2 ----
def load(files, kind, rmin=200, rmax=1e9):
    dr=[]
    for f in files:
        d=json.load(open(A+f))
        for x in d['droplets']:
            if x.get('kind','absorbing')==kind and 'dAdt' in x and rmin<=x['R_mean']<rmax:
                dr.append((x['name'],float(x['q']),x['R_mean'],x['dAdt']/(2*math.pi)))
    return dr
def fit2(dr,sign,gs):   # g* fixed: y = sign*s*(gs-g)*R - D
    g=np.array([x[1] for x in dr]); R=np.array([x[2] for x in dr]); y=np.array([x[3] for x in dr])
    M=np.stack([sign*(gs-g)*R,-np.ones_like(R)],axis=1); c,*_=np.linalg.lstsq(M,y,rcond=None); return c
def fit1(dr,sign,gs,s): # g*, s fixed: D = mean(sign*s*(gs-g)*R - y)
    g=np.array([x[1] for x in dr]); R=np.array([x[2] for x in dr]); y=np.array([x[3] for x in dr])
    return np.array([float(np.mean(sign*s*(gs-g)*R-y))])
def boot(f,dr,n=600):
    names=sorted({x[0] for x in dr}); by=collections.defaultdict(list)
    for x in dr: by[x[0]].append(x)
    rng=np.random.default_rng(5); out=[]
    for _ in range(n):
        pick=rng.choice(len(names),len(names)); out.append(f([x for i in pick for x in by[names[i]]]))
    return np.percentile(np.array(out),[16,84],axis=0)
conds={'r1':(['h2_drop_summary.json','h2_drop16_summary.json'],1.0,0.0459406,8.05),'r075':(['lad_r075_summary.json'],0.75,0.0434938,8.21),
       'p09':(['lad_p09_summary.json','ladact2_p09_summary.json'],1.0,0.0120209,16.66),'eta':(['lad_eta_summary.json'],1.0,0.0128490,11.91)}
for lab,(files,r,gs,s0) in conds.items():
    for kind,sign in [('absorbing',1.0),('active',-1.0)]:
        for rlo,rhi in [(200,1e9),(200,600),(600,1e9),(600,1200),(1200,1e9)]:
            dr=load(files,kind,rlo,rhi)
            if len(dr)<20: continue
            c=fit2(dr,sign,gs); lo,hi=boot(lambda d:fit2(d,sign,gs),dr)
            d1=fit1(dr,sign,gs,s0); l1,h1=boot(lambda d:fit1(d,sign,gs,s0),dr)
            print(f'{lab:5s} {kind:9s} R [{rlo:.0f},{rhi:.0e}) n={len(dr):3d} | g* fixed: s={c[0]/r:6.2f} D={c[1]/r:.3f} [{lo[1]/r:.3f},{hi[1]/r:.3f}] | g*, s fixed: D={d1[0]/r:.3f} [{l1[0]/r:.3f},{h1[0]/r:.3f}]   (per physical time)')
