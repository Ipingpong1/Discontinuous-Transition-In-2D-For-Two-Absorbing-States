"""Freeze corrective droplets, with a separately released background stage."""
import hashlib
import json
from pathlib import Path
import shutil
from common import atomic_json,seed

HERE=Path(__file__).resolve().parent
source=HERE/'results/analysis/front_reference_sensitivity.json'
baseline=json.loads(source.read_text())
rows=[r for r in baseline['rows'] if r['r']==.75 and r['refresh']==0 and r['L']==8192 and r['q']==.04349]
assert {r['parent'] for r in rows}==set(range(4))
groups=[g for g in baseline['groups'] if g['r']==.75 and g['refresh']==0 and g['q']==.04349]
assert len(groups)==1 and groups[0]['parents']==4
assert all(m['ci95'][0]>0 for m in groups[0]['methods'].values())
out=HERE/'calibrated_nucleation_r075';out.mkdir(exist_ok=True)
if (out/'manifest.jsonl').exists():raise FileExistsError('Stage manifest is immutable')
shutil.copy2(source,out/'baseline_front_reference_sensitivity.json')
tasks=[];parents=[];bulks=[]
for p in range(8):
    name=f'nuc075_L8192_parent_p{p}'
    parent=dict(id=name,kind='parent',experiment=3,role='nucleation_background',parent_id=p,
                L=8192,r=.75,refresh=0.,q=.04389,tau=1000000,geometry='bulk',seed=seed(name),deps=[])
    tasks.append(parent);parents.append(parent)
    name=f'nuc075_L8192_q0.0434900_bulk_p{p}'
    bulk=dict(parent,id=name,kind='evolve',q=.04349,tau=4000000,seed=seed(name),
              parent=parent['id'],deps=[parent['id']],frames=80,ppd=10)
    tasks.append(bulk);bulks.append(bulk)
for p,parent in enumerate(parents):
    for geometry,R in [('drop',R) for R in (512,1024,1536,2048)]+[('front',None)]:
        name=f'nuc075_L8192_q0.0434900_{geometry}'+(f'_R{R}' if R is not None else '')+f'_p{p}'
        t=dict(parent,id=name,kind='evolve',role='calibrated_nucleation',q=.04349,tau=4000000,
               seed=seed(name),parent=parent['id'],deps=[parent['id']]+[b['id'] for b in bulks],
               geometry=geometry,frames=80,ppd=10)
        if R is not None:t['R']=R
        tasks.append(t)
priority=lambda t:0 if t['kind']=='parent' else 1 if t['geometry']=='bulk' else 2 if t['geometry']=='drop' else 3
tasks.sort(key=lambda t:(priority(t),t.get('R',0),t['parent_id']))
assert len(tasks)==56 and len({t['seed'] for t in tasks})==len(tasks)
assert all(t.get('R',0)<=t['L']/4 for t in tasks)
ids={t['id'] for t in tasks};assert len(ids)==len(tasks) and all(d in ids for t in tasks for d in t['deps'])
payload=''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks)
(out/'manifest.jsonl').write_text(payload)
bench=json.loads((HERE/'results/bench/benchmark.json').read_text());rate=next(x['sites_per_second'] for x in bench if x['L']==8192 and x['refresh']==0)
cost=lambda rows:sum(t['L']**2*t['tau']/t['r']/rate for t in rows)/3600
atomic_json(out/'design.json',dict(
    rationale='Original absorbing-droplet backgrounds coarsen. Use the better resolved r=0.75, q=0.04349 calibration: absorbing advance under all three front references, finite bulk activity and a nearly steady domain scale near 60 sites. Prepare eight new independent parents and first check four-million-time-unit controls before releasing droplets.',
    manifest_sha256=hashlib.sha256(payload.encode()).hexdigest(),baseline_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    r=.75,refresh=0.,q=.04349,L=8192,parents=8,radii=[512,1024,1536,2048],tau=4000000,
    preparation_q=.04389,preparation_tau=1000000,total_tasks=56,new_parents=8,new_controls=8,new_droplets=32,new_fronts=8,
    calibration=groups[0],estimated_evolution_gpu_hours=cost(tasks),
    background_gpu_hours=cost([t for t in tasks if t['role']=='nucleation_background']),
    release_policy='Initially run only role nucleation_background. A separate explicit worker launch releases calibrated_nucleation after all eight controls are reviewed. No automated scientific release decision.',
    analysis_rules=['Use every planned parent and radius; retain disappearance, escape and unresolved trajectories.',
                    'Require all backgrounds to pass the original descriptive activity screen, and inspect domain-scale and block-order evolution before releasing droplets.',
                    'Assess v(R)=a-K/R conditionally on valid radius windows, with uncertainty resampled by parent.',
                    'Compare the curvature intercept with independently measured flat-front velocity; flat-front data are not inputs to the curvature fit.',
                    'A failed background check stops release and is reported as a scientific outcome, not silently bypassed.',
                    'The largest seed has R=L/4; inspect periodic-image and fitting-window effects before interpreting it.']))
print(json.dumps(dict(tasks=len(tasks),total_gpu_hours=cost(tasks),background_gpu_hours=cost([t for t in tasks if t['role']=='nucleation_background']))))
