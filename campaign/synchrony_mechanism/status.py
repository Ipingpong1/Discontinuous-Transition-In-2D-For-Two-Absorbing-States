"""Small read-only status report, safe for a login node."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import time
from dispatch import busy_task_locks

ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
a=ap.parse_args();root=a.root
path=root/'manifest.jsonl'
tasks=[json.loads(x) for x in path.read_text().splitlines()] if path.exists() else []
done={p.stem:json.loads(p.read_text()) for p in (root/'done').glob('*.json')}
failed=[json.loads(p.read_text()) for p in (root/'failed').glob('*.json')]
by=Counter((str(t['experiment']),'done' if t['id'] in done else 'remaining') for t in tasks)
by_role=Counter((t.get('role','unclassified'),'done' if t['id'] in done else 'remaining') for t in tasks)
queue=subprocess.run(['squeue','-h','-u','mo2273','-o','%i|%j|%T|%M|%R'],capture_output=True,text=True)
if queue.returncode:
    raise RuntimeError(queue.stderr)
benchmark=root/'bench/benchmark.json'
rates=json.loads(benchmark.read_text()) if benchmark.exists() else []
remaining_gpu_s=0
for t in tasks:
    if t['id'] in done or t['kind'] not in ('parent','evolve'):continue
    options=[x for x in rates if x['refresh']==t['refresh']]
    if options:
        rate=min(options,key=lambda x:abs(x['L']-t['L']))['sites_per_second']
        remaining_gpu_s+=t['L']**2*t['tau']/t['r']/rate
all_done=bool(tasks) and all(t['id'] in done for t in tasks) and not failed
busy=busy_task_locks(root,[t['id'] for t in tasks]) if all_done else None
report=dict(checked_at=time.time(),total=len(tasks),done=len(done),failed=failed,
    outputs_quiescent=all_done and not busy,busy_completed_tasks=busy,
    by_experiment={exp:{s:by[(exp,s)] for s in ('done','remaining')} for exp in ('1','2','3','4')},
    by_role={role:{s:by_role[(role,s)] for s in ('done','remaining')} for role in sorted({t.get('role','unclassified') for t in tasks})},
    queue=[s for s in queue.stdout.splitlines() if 'sync_' in s],benchmark=rates,
    remaining_evolution_gpu_hours=remaining_gpu_s/3600 if rates else None,
    eta_caveat='Evolution only; excludes reductions, prediction fit, queue time, and adaptive follow-up.',
    latest=sorted(done.values(),key=lambda x:x['completed'],reverse=True)[:5])
print(json.dumps(report))
