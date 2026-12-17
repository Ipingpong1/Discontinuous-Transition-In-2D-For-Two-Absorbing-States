"""Freeze an independent size/duration test of the calibrated r=0.75 front."""
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np
from common import atomic_json,seed
from analyze import interval

HERE=Path(__file__).resolve().parent
source_path=HERE/'results/analysis/front_reference_sensitivity.json'
source=json.loads(source_path.read_text())
q0,q1,target=.04349,.04355,.043498
groups={q:{row['parent']:row for row in source['rows'] if row['r']==.75 and row['refresh']==0 and row['q']==q and row['L']==8192} for q in (q0,q1)}
assert all(set(g)==set(range(4)) for g in groups.values())
v=np.array([[groups[q][p]['slopes']['paired_time'] for q in (q0,q1)] for p in range(4)])
assert v[:,0].mean()>0 and v[:,1].mean()<0
fraction=(target-q0)/(q1-q0);forecast=(1-fraction)*v[:,0]+fraction*v[:,1]
rng=np.random.default_rng(20261124);means=v[rng.integers(4,size=(10000,4))].mean(axis=1)
roots=q0+(q1-q0)*means[:,0]/(means[:,0]-means[:,1])
out=HERE/'size_confirmation_r075';out.mkdir(exist_ok=True)
if (out/'manifest.jsonl').exists():raise FileExistsError('Stage manifest is immutable')
shutil.copy2(source_path,out/'baseline_front_reference_sensitivity.json')
tasks=[]
for L in (8192,16384):
    for p in range(8):
        name=f'size_r075_L{L}_parent_p{p}'
        parent=dict(id=name,kind='parent',experiment=3,role='front_size_confirmation',
                    parent_id=p,L=L,r=.75,refresh=0.,q=.04389,tau=1000000,
                    geometry='bulk',seed=seed(name),deps=[])
        tasks.append(parent)
        for geometry in ('bulk','front'):
            name=f'size_r075_L{L}_q{target:.7f}_{geometry}_p{p}'
            tasks.append(dict(parent,id=name,kind='evolve',q=target,tau=4000000,
                              seed=seed(name),parent=parent['id'],deps=[parent['id']],
                              geometry=geometry,frames=80,ppd=10))
# Finish all independent preparations, then distribute both sizes through the
# worker queue. No parents or evolved trajectories are shared across sizes.
tasks.sort(key=lambda t:(t['kind']!='parent',t['parent_id'],t['L'],t['geometry']))
assert len(tasks)==48 and len({t['id'] for t in tasks})==48
assert len({t['seed'] for t in tasks})==48
payload=''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks)
with (out/'manifest.jsonl').open('x') as f:f.write(payload)
bench=json.loads((HERE/'results/bench/benchmark.json').read_text())
rate=next(x['sites_per_second'] for x in bench if x['L']==8192 and x['refresh']==0)
cost=sum(t['L']**2*t['tau']/t['r']/rate for t in tasks)/3600
atomic_json(out/'design.json',dict(
    rationale='Completed r=0.75 calibrations bracket opposite front directions with persistent bulk activity. Test the interpolated reversal using independent parents at two sizes and two observation horizons. This checks size and aging sensitivity before interpreting the finite activity plateau as coexistence.',
    manifest_sha256=hashlib.sha256(payload.encode()).hexdigest(),
    baseline_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
    total_tasks=48,new_parents=16,new_evolution_tasks=32,
    r=.75,refresh=0.,q=target,sizes=[8192,16384],parents_per_size=8,
    preparation_q=.04389,preparation_tau=1000000,production_tau=4000000,
    observation_horizons=[2000000,4000000],frames=80,
    independent_parents_across_sizes=True,
    interpolation=dict(q_bracket=[q0,q1],baseline_velocities=v.tolist(),
                       estimated_zero=float(q0+(q1-q0)*v[:,0].mean()/(v[:,0].mean()-v[:,1].mean())),
                       zero_parent_bootstrap_ci95=np.quantile(roots,[.025,.975]).tolist(),
                       expected_velocity_at_target=interval(forecast),
                       note='Bootstrap intervals quantify baseline mean uncertainty from four parents; they omit mobility nonlinearity, systematic errors and new-sample prediction error.'),
    estimated_evolution_gpu_hours=cost,
    estimate_caveat='Extrapolates L=8192 throughput to L=16384, excluding reduction and queue time.',
    decision_rules=['Analyze each size separately; never pool same-numbered parents across sizes.',
                    'Compare 2M and 4M within the same parent as paired observations; compare sizes with independent parent resampling.',
                    'Use the original front/reference screens and inspect spatial ordering and correlations.',
                    'If a size/time-dependent velocity shift remains, the chosen q is not established coexistence; do not claim an order determination from this single-point test.']))
print(json.dumps(dict(tasks=len(tasks),gpu_hours=cost,forecast=interval(forecast),zero_ci=np.quantile(roots,[.025,.975]).tolist())))
