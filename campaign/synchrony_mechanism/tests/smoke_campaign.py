"""Small end-to-end campaign, including prediction gate and data reduction."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser();ap.add_argument('--build',type=Path,required=True);ap.add_argument('--root',type=Path,required=True)
a=ap.parse_args();a.root.mkdir(parents=True,exist_ok=True)
all_tasks=[json.loads(x) for x in (HERE/'campaign.jsonl').read_text().splitlines()]
tasks=[]
for t in all_tasks:
    selected=(t['id'] in ('micro_parent_00','micro_parent_01','micro_parent_20','micro_parent_24') or
              (t['kind']=='micro' and t['parent_id'] in (0,1,20,24) and t['geometry'] in ('bulk','front') and
               t['q']==.046 and (t['id'].endswith('_r1') or t['id'].endswith('_fresh') or
                                (t['parent_id']==24 and t['id'].endswith('_half')))))
    if selected:
        t.update(L=512,tau=200,R=64,clones=4)
        tasks.append(t)
train=[t['id'] for t in tasks if t['kind']=='micro' and t['role']=='calibration']
fit=next(t for t in all_tasks if t['kind']=='fit')
fit['deps']=train+[t['id'] for t in tasks if t['kind']=='parent']
tasks.append(fit)
template=next(t for t in tasks if t['kind']=='parent').copy()
for geometry in ('bulk','front','drop','active_drop'):
    t=dict(template,id='smoke_'+geometry,kind='evolve',parent='micro_parent_00',deps=['micro_parent_00'],
           geometry=geometry,tau=200,R=64,frames=4)
    tasks.append(t)
(a.root/'manifest.jsonl').write_text(''.join(json.dumps(t)+'\n' for t in tasks))
subprocess.run([sys.executable,HERE/'runner.py','--root',a.root,'--build',a.build,'--budget','900'],check=True)
assert len(list((a.root/'done').glob('*.json')))==len(tasks)
freeze=json.loads((a.root/'out/freeze_closure/freeze.json').read_text())
assert freeze['heldout_predictions']
fit_done=json.loads((a.root/'done/freeze_closure.json').read_text())['completed']
for name in freeze['heldout_predictions']:
    assert json.loads((a.root/'done'/f'{name}.json').read_text())['completed']>fit_done
last_holdout=max(json.loads((a.root/'done'/f'{name}.json').read_text())['completed'] for name in freeze['heldout_predictions'])
for name in ('smoke_bulk','smoke_front','smoke_drop','smoke_active_drop'):
    record=json.loads((a.root/'done'/f'{name}.json').read_text())
    assert record['completed']-record['seconds']>last_holdout
print('END_TO_END_SMOKE_PASSED',len(tasks),'tasks')
