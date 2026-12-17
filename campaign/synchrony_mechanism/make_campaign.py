"""Generate an immutable first campaign; later stages get separate manifests."""
import argparse
import json
from pathlib import Path
from common import seed

ap = argparse.ArgumentParser()
ap.add_argument('--out', type=Path, default=Path('campaign.jsonl'))
a = ap.parse_args()
tasks = []


def add(name, experiment, kind='evolve', **kw):
    task = dict(id=name, experiment=experiment, kind=kind, seed=seed(name), deps=[], r=1., refresh=0.,
                q=.0462, L=1024, tau=200000, geometry='bulk', role='calibration', **{})
    task.update(kw)
    if task.get('parent'):
        task['deps'] = list(dict.fromkeys([task['parent']] + task['deps']))
    tasks.append(task)
    return name


# Paired configurations: 32 independent parent seeds, two preparation dynamics.
# Every clone at a given q starts from precisely the same carved configuration.
train_ids = []
for p in range(32):
    source_r = 1 if p % 2 == 0 else .5
    parent = add(f'micro_parent_{p:02}',1,kind='parent',r=source_r,q=.0462 if source_r==1 else .0418,
                 tau=300000, parent_id=p)
    for geometry in ('bulk','front','drop'):
        for q in (.0415,.0460):
            for label,r,lam in (('r1',1,0),('r09',.9,0),('r05',.5,0),('r025',.25,0),
                                ('fresh',1,1),('r075',.75,0),('half',1,.5)):
                held = p>=24 or label in ('r075','half')
                name=f'micro_p{p:02}_{geometry}_q{q:.4f}_{label}'
                add(name,4 if held else 1,kind='micro',parent=parent,parent_id=p,geometry=geometry,
                    q=q,r=r,refresh=lam,clones=16,R=192,
                    role='holdout' if held else 'calibration',deps=['freeze_closure'] if held else [])
                if not held:
                    train_ids.append(name)
add('freeze_closure',4,kind='fit',deps=train_ids+[f'micro_parent_{p:02}' for p in range(32)],tau=0)

# Front calibration of r=.9 and .5, and explicit held-out r=.75 front dynamics.
# Fresh-parent burn-in uses the same timing protocol as the target experiment.
for label,r,lam,qs,L,Rlist in (
        ('r09',.9,0,.04488,4096,(256,384,512,640)),
        ('r05',.5,0,.04138,8192,(512,768,1024,1280)),
        ('r075',.75,0,.04349,8192,(512,768,1024,1280))):
    for p in range(8):
        parent=add(f'macro_parent_{label}_{p}',3,kind='parent',r=r,refresh=lam,q=qs+.0004,L=L,
                   tau=1000000,parent_id=p)
        if p<4:
            for dq in (-.00006,0,.00006):
                for geometry in ('front','bulk'):
                    add(f'cal_{label}_{geometry}_q{qs+dq:.5f}_p{p}',3,parent=parent,parent_id=p,
                        geometry=geometry,r=r,refresh=lam,q=qs+dq,L=L,tau=2000000,frames=40)
        if label!='r075':
            for dq in (-.00008,-.00004):
                for R in Rlist:
                    add(f'drop_{label}_q{qs+dq:.5f}_R{R}_p{p}',3,parent=parent,parent_id=p,
                        geometry='drop',R=R,r=r,q=qs+dq,L=L,tau=3000000,frames=60)
                # Every parent has a matching unseeded quench control.
                add(f'control_{label}_q{qs+dq:.5f}_p{p}',3,parent=parent,parent_id=p,
                    geometry='bulk',r=r,q=qs+dq,L=L,tau=3000000,frames=30)
            if p<4:
                add(f'active_control_{label}_p{p}',3,parent=parent,parent_id=p,
                    geometry='bulk',r=r,q=qs+.00004,L=L,tau=3000000,frames=60)
                for R in (Rlist[1],Rlist[-1]):
                    add(f'active_{label}_R{R}_p{p}',3,parent=parent,parent_id=p,
                        geometry='active_drop',R=R,r=r,q=qs+.00004,L=L,tau=3000000,frames=60)

# This broad first pass brackets a previously unmeasured phase boundary.
# It cannot by itself establish transition order: refinement and L doubling follow.
for lam in (.5,1):
    for p in range(4):
        parent=add(f'refresh_parent_l{lam}_p{p}',2,kind='parent',refresh=lam,q=.065,L=4096,
                   tau=300000,parent_id=p)
        for q in (.032,.036,.040,.044,.048,.052):
            for geometry in ('bulk','front'):
                add(f'refresh_l{lam}_q{q:.3f}_{geometry}_p{p}',2,parent=parent,parent_id=p,
                    geometry=geometry,refresh=lam,q=q,L=4096,tau=1000000,frames=25)

ids = {t['id'] for t in tasks}
assert len(ids)==len(tasks)
for t in tasks:
    assert all(d in ids for d in t['deps'])
# Stable scheduling prioritises parents and unblocks micro inference early.
priority={'parent':0,'micro':1,'fit':2,'evolve':3}
tasks.sort(key=lambda t: (priority[t['kind']],t['role']=='holdout',t['id']))
a.out.write_text(''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks))
print(f'{len(tasks)} tasks -> {a.out}')
