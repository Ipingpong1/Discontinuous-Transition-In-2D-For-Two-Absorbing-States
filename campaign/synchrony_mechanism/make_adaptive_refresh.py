"""Second adaptive stage, selected from completed broad/refinement runs."""
import hashlib
import json
from pathlib import Path
from common import atomic_json
from make_refresh_refinement import make_tasks

HERE=Path(__file__).resolve().parent
source_path=HERE/'campaign.jsonl'
source=[json.loads(line) for line in source_path.read_text().splitlines()]
out=HERE/'refresh_adaptive';out.mkdir(exist_ok=True)
if (out/'manifest.jsonl').exists():raise FileExistsError('Existing stage manifest is immutable')
tasks=[];reused=[]
for refresh,qs,tag in ((1.,(.037,.038,.039),'refine_full'),
                       (.5,(.04125,.04150,.04175),'narrow_half')):
    new,old=make_tasks(source,refresh,qs,4096,4,2000000,tag)
    tasks.extend(new);reused.extend(old)
tasks.sort(key=lambda t:(t['kind']!='parent',-t['refresh'],t['q'],t['geometry'],t['parent_id']))
assert len(tasks)==56 and len({t['id'] for t in tasks})==56 and len(set(reused))==8
payload=''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks)
with (out/'manifest.jsonl').open('x') as f:f.write(payload)
atomic_json(out/'design.json',dict(
    rationale='Completed half-refresh runs order and decay at q=0.041, while all four q=0.042 bulk controls remain active near 0.247 and active fronts erase the absorbing band. Completed full-refresh controls decay at q=0.036; at q=0.040 all four bulk controls and four front runs reach activity near 0.224. Refine both intervals, prioritizing full refresh.',
    source_manifest_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
    manifest_sha256=hashlib.sha256(payload.encode()).hexdigest(),reused_parents=reused,
    total_tasks=56,new_evolution_tasks=48,new_parent_tasks=0,
    grids=[dict(refresh=1.,q=[.037,.038,.039]),dict(refresh=.5,q=[.04125,.04150,.04175])],
    L=4096,parents_per_setting=4,tau=2000000,
    estimated_evolution_gpu_hours=4.55,
    caveat='These adaptive brackets do not determine transition order. Size and droplet checks require boundary calibration first.'))
print('ADAPTIVE_REFRESH_STAGE',len(tasks),'tasks;',len(reused),'verified-parent imports required')
