"""Exercise two independent sizes and paired observation horizons end to end."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
from common import seed
from size_analysis import independent_difference,truncate_series
from analyze import interval

ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--build',type=Path,required=True)
a=ap.parse_args();root=a.root.resolve();root.mkdir()
source=[json.loads(line) for line in (HERE/'size_confirmation_r075/manifest.jsonl').read_text().splitlines()]
selected=[t for t in source if t['parent_id']<2]
rename=lambda name:'smoke_'+name.replace('_L8192_','_L512_').replace('_L16384_','_L1024_')
tasks=[]
for old in selected:
    t=dict(old,id=rename(old['id']),L={8192:512,16384:1024}[old['L']],
           tau=300 if old['kind']=='parent' else 600,seed=seed(rename(old['id'])),deps=[rename(d) for d in old['deps']])
    if 'parent' in old:t['parent']=rename(old['parent'])
    if old['kind']=='evolve':t['frames']=40
    tasks.append(t)
(root/'manifest.jsonl').write_text(''.join(json.dumps(t)+'\n' for t in tasks))
(root/'design.json').write_text(json.dumps(dict(observation_horizons=[300,600],r=.75,q=.043498)))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
subprocess.run([sys.executable,HERE/'runner.py','--root',root,'--build',a.build.resolve(),'--budget','180'],env=env,check=True)
for script in ('analyze.py','plot_results.py','size_analysis.py'):
    subprocess.run([sys.executable,HERE/script,'--root',root],env=env,check=True)
subprocess.run([sys.executable,HERE/'audit_outputs.py','--root',root,'--require-complete'],env=env,check=True)
report=json.loads((root/'analysis/size_confirmation.json').read_text())
assert len(report['groups'])==4 and all(g['complete'] and g['expected']==2 for g in report['groups'])
assert {g['L'] for g in report['groups']}=={512,1024}
assert len(report['size_comparisons'])==2 and len(report['paired_aging'])==2
data=[1.,2.,3.,4.]
assert independent_difference(data,data)['ci95'][0]<0<independent_difference(data,data)['ci95'][1]
assert interval(np.array(data)-data)['ci95']==[0.,0.]
series=np.column_stack((np.arange(11),np.zeros(11),np.arange(11)/20))
short=truncate_series(series,.5,3.75)
assert short[-1,0]==3.75 and short[-1,2]==.375 and np.all(np.diff(short[:,0])>0)
print('TWO_SIZE_PAIRED_HORIZON_SMOKE_PASSED',len(tasks),'tasks')
