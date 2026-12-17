"""Exercise independent L=8192 parents, full refresh, and bulk/front analysis."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
from make_refresh_refinement import make_tasks

parser=argparse.ArgumentParser()
parser.add_argument('--root',type=Path,required=True)
parser.add_argument('--build',type=Path,required=True)
a=parser.parse_args()
assert not (a.root/'manifest.jsonl').exists(),'Use a fresh smoke directory'
a.root.mkdir(parents=True,exist_ok=True)
tasks,reused=make_tasks([],1.,[.03649],8192,2,1200,'smoke_full_size')
assert len(tasks)==6 and not reused and len({t['seed'] for t in tasks})==6
for task in tasks:
    if task['kind']=='parent':task['tau']=500
    else:task['frames']=16
(a.root/'manifest.jsonl').write_text(''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks))
for command in (
    [HERE/'runner.py','--root',a.root,'--build',a.build,'--budget','300'],
    [HERE/'analyze.py','--root',a.root],
    [HERE/'plot_results.py','--root',a.root],
    [HERE/'front_montage.py','--root',a.root,'--r','1','--refresh','1','--q','.03649','--L','8192'],
    [HERE/'audit_outputs.py','--root',a.root,'--require-complete'],
):
    subprocess.run([sys.executable,*map(str,command)],check=True)
assert len(list((a.root/'done').glob('*.json')))==6
assert not list((a.root/'failed').glob('*.json'))
print('FULL_REFRESH_L8192_SMOKE_PASSED 6 tasks')
