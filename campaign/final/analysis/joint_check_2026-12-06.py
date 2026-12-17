"""Joint check of the p = 1/2 droplet fits, old series against H2 (2026-12-06, rough).

    python3 joint_check_2026-12-06.py

Reads the analyze_drop.py summaries of campaign/firstorder/drop (old series, with the 24 cut bands)
and of campaign/final/analysis (H2).  Prints the pooled law for each data set and for both together,
for cuts in the radius and in q, for the active patches, and the scatter of the rates by group.
Source of Section 2 of reports/unified_direction_2026-12-06.md.  To be cleaned before its numbers
enter the manuscript.
"""
import json, math, collections, numpy as np
B='/home/mo2273/Desktop/dn/campaign/'
old=[B+'firstorder/drop/'+f for f in ['drop_summary.json','drop3_summary.json','dropbig_summary.json']]
new=[B+'final/analysis/'+f for f in ['h2_drop_summary.json','h2_drop16_summary.json']]
def load(files, kind='absorbing', rmin=200):
    dr=[]; bd=[]
    for f in files:
        try: d=json.load(open(f))
        except Exception as e: print('skip',f,e); continue
        for x in d['droplets']:
            if x.get('kind','absorbing')==kind and 'dAdt' in x and x['R_mean']>=rmin:
                dr.append((x['name'],float(x['q']),x['R_mean'],x['dAdt']/(2*math.pi),x['t_end']-d['tmin'],x['R0'],x.get('vanished_at')))
        for q,v in d.get('flat',{}).items():
            for i,x in enumerate(v['values']): bd.append((f'{f[-20:]}_band_q{q}_{i}',float(q),x))
    return dr,bd
Q0=0.04594
def fit(dr,bd,sb_rel=None,sign=1.0):
    Ad=np.array([[sign*R,-sign*(q-Q0)*R,-1.0] for _,q,R,*_ in dr]); yd=np.array([x[3] for x in dr])
    if bd:
        Ab=np.array([[1.0,-(q-Q0),0.0] for _,q,_ in bd]); yb=np.array([v for *_,v in bd])
    sd,sb=0.065,0.5e-4
    for _ in range(30):
        A=Ad/sd; y=yd/sd
        if bd: A=np.vstack([A,Ab/sb]); y=np.concatenate([y,yb/sb])
        c,*_=np.linalg.lstsq(A,y,rcond=None)
        nsd=math.sqrt(((yd-Ad@c)**2).mean()); 
        nsb=math.sqrt(((yb-Ab@c)**2).mean()) if bd else sb
        if abs(nsd-sd)<1e-7 and abs(nsb-sb)<1e-10: break
        sd,sb=nsd,nsb
    return c[1],Q0+c[0]/c[1],c[2],sd,sb
def boot(dr,bd,sign=1.0,n=1000):
    names=sorted({x[0] for x in dr}|{x[0] for x in bd}); by=collections.defaultdict(lambda:([],[]))
    for x in dr: by[x[0]][0].append(x)
    for x in bd: by[x[0]][1].append(x)
    rng=np.random.default_rng(1); out=[]
    for _ in range(n):
        pick=rng.choice(len(names),len(names)); d2=[];b2=[]
        for i in pick: d2+=by[names[i]][0]; b2+=by[names[i]][1]
        try: out.append(fit(d2,b2,sign=sign)[:3])
        except Exception: pass
    return np.percentile(np.array(out),[16,84],axis=0)
do,bo=load(old); dn,bn=load(new)
print('old droplets',len(do),'old bands',len(bo),'new droplets',len(dn),'new bands',len(bn))
for lab,dr,bd in [('old drops only',do,[]),('old drops+bands (manuscript)',do,bo),('new drops only',dn,[]),('new drops + old bands',dn,bo),('all drops, no bands',do+dn,[]),('all drops + bands',do+dn,bo)]:
    s,qs,D,sd,sb=fit(dr,bd); lo,hi=boot(dr,bd)
    print(f'{lab:32s} s={s:.2f} [{lo[0]:.2f},{hi[0]:.2f}] q*={qs:.7f} [{lo[1]:.7f},{hi[1]:.7f}] D={D:.3f} [{lo[2]:.3f},{hi[2]:.3f}] D/s={D/s:.5f} sd={sd:.3f} sb={sb*1e4:.2f}e-4  Rc(88,90,92,93)='+','.join(f'{D/(s*(qs-q)):.0f}' for q in [0.04588,0.04590,0.04592,0.04593]))
# band-only slope
qb=np.array([b[1] for b in bo]); vb=np.array([b[2] for b in bo]); P=np.polyfit(qb-Q0,vb,1); print('bands only: slope',-P[0],'zero',Q0+P[1]/(-P[0]) if P[0]!=0 else None, 'n',len(bo))
for lim in [3e-5,6.1e-5]:
    m=np.abs(qb-Q0)<=lim; P=np.polyfit(qb[m]-Q0,vb[m],1); print(' bands |dq|<=%g: slope %.2f zero %.7f n %d'%(lim,-P[0],Q0-P[1]/P[0],m.sum()))
# restricted ranges for droplets: dependence on R range and q
for lab,dr in [('old',do),('new',dn)]:
    for rlo,rhi in [(200,600),(600,1e9),(200,1e9),(400,1e9)]:
        sub=[x for x in dr if rlo<=x[2]<rhi]
        if len(sub)>20:
            s,qs,D,sd,sb=fit(sub,[]); print(f'  {lab} R in [{rlo},{rhi}): n={len(sub)} s={s:.2f} q*={qs:.7f} D={D:.3f}')
    for qsel,name in [(lambda q:q<0.045935,'q<=0.04593'),(lambda q:q>0.045935,'q>=0.04594')]:
        sub=[x for x in dr if qsel(x[1])]
        if len(sub)>20:
            s,qs,D,sd,sb=fit(sub,[]); print(f'  {lab} {name}: n={len(sub)} s={s:.2f} q*={qs:.7f} D={D:.3f}')
# active
da,_=load(old,kind='active'); dna,_=load(new+[B+'final/analysis/h2_drop_summary.json'][:0],kind='active')
import glob
print('active old',len(da),'active new',len(dna))
for lab,dr in [('active old',da),('active new',dna),('active all',da+dna)]:
    if len(dr)>10:
        s,qs,D,sd,sb=fit(dr,[],sign=-1.0); print(f'  {lab}: n={len(dr)} s={s:.2f} q*={qs:.7f} D={D:.3f} sd={sd:.3f}')
# scatter vs R and T for new droplets
print('scatter of y by group (new): q R0 n T std(y) meanR')
g=collections.defaultdict(list)
for x in dn: g[(x[1],x[5],x[4])].append(x)
for k in sorted(g):
    v=g[k]; 
    if len(v)>=8:
        y=np.array([x[3] for x in v]); R=np.mean([x[2] for x in v]); nv=sum(1 for x in v if x[6] is not None)
        print(f'  q={k[0]:.5f} R0={k[1]:6.0f} T={k[2]:.2e} n={len(v):2d} vanished={nv:2d} meanR={R:6.0f} mean y={y.mean():+.3f} std y={y.std(ddof=1):.3f}  std^2*T/(2R)={y.var(ddof=1)*k[2]/(2*R):.2f}')
