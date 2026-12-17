"""Freeze a closer r=0.5 front/background test and its pre-run velocity forecast."""
import hashlib
import json
from pathlib import Path
from common import atomic_json,seed
from analyze import interval

HERE=Path(__file__).resolve().parent
source_path=HERE/'campaign.jsonl'
source=[json.loads(line) for line in source_path.read_text().splitlines()]
diagnostic=HERE/'results/analysis/front_reference_sensitivity.json'
rows=json.loads(diagnostic.read_text())['rows']
paired={}
for q in (.04138,.04144):
    group={row['parent']:row for row in rows if row['r']==.5 and row['refresh']==0 and row['q']==q}
    assert set(group)==set(range(4)), 'Need both complete, eligible calibration groups'
    paired[q]=group
# Linear extrapolation over 1e-5 beyond the observed 6e-5 interval, by parent.
forecast=[(7*paired[.04138][p]['slopes']['paired_time']-
            paired[.04144][p]['slopes']['paired_time'])/6 for p in range(4)]
out=HERE/'half_rate_front_refinement';out.mkdir(exist_ok=True)
if (out/'manifest.jsonl').exists():raise FileExistsError('Stage manifest is immutable')
tasks=[];reused=[]
for p in range(4):
    matches=[t for t in source if t['kind']=='parent' and t['experiment']==3
             and t['r']==.5 and t['refresh']==0 and t['L']==8192 and t['parent_id']==p]
    assert len(matches)==1
    parent=matches[0];tasks.append(dict(parent));reused.append(parent['id'])
    for geometry in ('bulk','front'):
        name=f'narrow_r05_L8192_q0.0413700_{geometry}_p{p}'
        tasks.append(dict(parent,id=name,kind='evolve',seed=seed(name),q=.04137,
                          parent=parent['id'],deps=[parent['id']],tau=2000000,
                          geometry=geometry,frames=80,ppd=10,role='front_refinement'))
tasks.sort(key=lambda t:(t['kind']!='parent',t['geometry'],t['parent_id']))
assert len(tasks)==12 and len({t['id'] for t in tasks})==12
payload=''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks)
with (out/'manifest.jsonl').open('x') as f:f.write(payload)
atomic_json(out/'design.json',dict(
    rationale='At r=0.5, q=0.04138 has persistent active controls and front velocity compatible with zero; q=0.04144 has persistent active controls and active invasion. The older q=0.04132 controls coarsen and cannot calibrate coexistence. Test a closer lower point to see whether absorbing invasion occurs while the matched active backgrounds persist.',
    source_manifest_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
    manifest_sha256=hashlib.sha256(payload.encode()).hexdigest(),
    diagnostic_sha256=hashlib.sha256(diagnostic.read_bytes()).hexdigest(),
    reused_parents=reused,total_tasks=12,new_evolution_tasks=8,new_parent_tasks=0,
    r=.5,refresh=0,q=.04137,L=8192,parents_per_setting=4,tau=2000000,
    forecast=dict(formula='v(0.04137) = [7 v(0.04138) - v(0.04144)] / 6',
                  positive_sign='absorbing phase advances',parent_values=forecast,
                  parent_bootstrap=interval(forecast),
                  interpretation='Conditional linear extrapolation, with uncertainty from four parents only; it excludes mobility nonlinearity and systematic errors. No velocity interpretation if the matched bulk backgrounds fail the prespecified screen.'),
    estimated_evolution_gpu_hours=1.30,
    caveat='Adaptive boundary calibration, not an independent determination of transition order. Retain all parent outcomes, including decaying bulk backgrounds.'))
print(json.dumps(dict(tasks=len(tasks),reused_parents=reused,forecast=interval(forecast))))
