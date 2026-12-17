"""Check staged release and exact carving at the largest R=L/4 seed."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
from common import seed
import carve

ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--build',type=Path,required=True)
a=ap.parse_args();root=a.root.resolve();root.mkdir()
source=[json.loads(x) for x in (HERE/'calibrated_nucleation_r075/manifest.jsonl').read_text().splitlines()]
selected=[t for t in source if t['parent_id']<2];ids={t['id'] for t in selected}
def rename(name):
    return 'smoke_'+re.sub(r'_R(\d+)_',lambda m:f'_R{int(m[1])//2}_',name.replace('_L8192_','_L4096_'))
tasks=[]
for t in selected:
    new=dict(t,id=rename(t['id']),L=4096,tau=300 if t['kind']=='parent' else 1000,
             seed=seed(rename(t['id'])),deps=[rename(d) for d in t['deps'] if d in ids])
    if 'parent' in t:new['parent']=rename(t['parent'])
    if 'R' in t:new['R']=t['R']//2
    if t['kind']=='evolve':new.update(frames=40,ppd=0)
    tasks.append(new)
assert len(tasks)==14 and len({t['id'] for t in tasks})==14
(root/'manifest.jsonl').write_text(''.join(json.dumps(t)+'\n' for t in tasks))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
base=[sys.executable,HERE/'runner.py','--root',root,'--build',a.build.resolve(),'--budget','300']
subprocess.run(base+['--roles','nucleation_background'],check=True,env=env)
background={t['id'] for t in tasks if t['role']=='nucleation_background'}
assert {p.stem for p in (root/'done').glob('*.json')}==background
assert not any((root/'out'/t['id']).exists() for t in tasks if t['role']=='calibrated_nucleation')
subprocess.run(base+['--roles','calibrated_nucleation'],check=True,env=env)
for t in tasks:
    if t['geometry']!='drop' or t['R']!=1024:continue
    _,initial,_=carve.read(root/'out'/t['id']/'initial.ckpt')
    _,parent,_=carve.read(root/'out'/t['parent']/'final.ckpt')
    yy,xx=np.ogrid[:t['L'],:t['L']];disk=(xx-t['L']/2)**2+(yy-t['L']/2)**2<=t['R']**2
    assert np.all(initial[disk]==t['parent_id']%2)
    assert np.array_equal(initial[~disk],parent[~disk])
for script in ('analyze.py','plot_results.py'):
    subprocess.run([sys.executable,HERE/script,'--root',root],check=True,env=env)
subprocess.run([sys.executable,HERE/'audit_outputs.py','--root',root,'--require-complete'],check=True,env=env)
results=json.loads((root/'analysis/results.json').read_text())
assert len([r for r in results['macro']['runs'] if r['geometry']=='drop'])==8
print('STAGED_NUCLEATION_SMOKE_PASSED',len(tasks),'tasks; production withheld until explicit release; R=L/4 carving exact')
