"""Read-only workstation watcher; syncs compact results and analyses locally.

No submissions, cancellations, recursive resubmissions, or auto scientific claims.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from common import atomic_json

HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--interval',type=int,default=60)
ap.add_argument('--max-sync-minutes',type=float,default=10,
                help='Sync new completions at least this often during slow macro runs')
ap.add_argument('--status-timeout',type=float,default=180,
                help='Allow full-campaign NFS lock checks to finish after every task completes')
ap.add_argument('--root',type=Path,default=HERE/'results')
ap.add_argument('--remote-run',default='/scratch/mo2273/dn_sync_mechanism/run')
ap.add_argument('--remote-code',default='/scratch/mo2273/dn_sync_mechanism/code')
ap.add_argument('--once',action='store_true')
a=ap.parse_args();a.root.mkdir(parents=True,exist_ok=True)
lock=open(a.root/'watch.lock','w')
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
lock.write(str(os.getpid()));lock.flush()
last_sync=-1
last_sync_time=0.
last_phases=set()
while True:
    try:
        result=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15','torch',
             f'python3 {a.remote_code}/status.py --root {a.remote_run}'],capture_output=True,text=True,timeout=a.status_timeout,check=True)
        status=json.loads(result.stdout);atomic_json(a.root/'status.json',status)
        count=status['done']
        final_ready=count==status['total'] and status.get('outputs_quiescent',False)
        phases={k for k,v in status['by_experiment'].items() if v['done'] and not v['remaining']}
        phases|={f'role:{k}' for k,v in status.get('by_role',{}).items() if v['done'] and not v['remaining']}
        new_phases=phases-last_phases
        print(time.strftime('%F %T'),f"{count}/{status['total']} complete; {len(status['failed'])} failures; queue {status['queue']}",flush=True)
        # Transfer reduced data only, under names ignored by source rsync/git.
        sync_step=min(50,max(1,status['total']//10))
        time_due=count!=last_sync and time.monotonic()-last_sync_time>=a.max_sync_minutes*60
        if count>=last_sync+sync_step or time_due or new_phases or final_ready or a.once:
            cmd=['rsync','-az','--copy-dirlinks','--prune-empty-dirs','--include=*/','--include=*.json','--include=*.jsonl',
                 '--include=*.npz','--include=series.txt','--include=*.log','--exclude=*',
                 f'torch:{a.remote_run}/',str(a.root)+'/']
            subprocess.run(cmd,check=True,timeout=300)
            # Only local compute; missing data from a transfer race is retried later.
            subprocess.run([sys.executable,HERE/'analyze.py','--root',a.root],check=True,timeout=600,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            subprocess.run([sys.executable,HERE/'plot_results.py','--root',a.root],check=True,timeout=180,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            manifest=[json.loads(line) for line in (a.root/'manifest.jsonl').read_text().splitlines()]
            if any(t['kind']=='micro' for t in manifest) and (new_phases & {'1','4'} or count==status['total']):
                for script in ('interface_response.py','closure_assessment.py'):
                    subprocess.run([sys.executable,HERE/script,'--root',a.root],check=True,timeout=600,
                                   env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            if any(t.get('role')=='timing_quench' for t in manifest):
                subprocess.run([sys.executable,HERE/'timing_analysis.py','--root',a.root],check=True,timeout=300,
                               env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            if any(t.get('role')=='front_size_confirmation' for t in manifest):
                subprocess.run([sys.executable,HERE/'size_analysis.py','--root',a.root],check=True,timeout=300,
                               env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
            last_sync=count
            last_sync_time=time.monotonic()
            last_phases=phases
        if status['total'] and final_ready:
            print('CAMPAIGN_COMPLETE_AND_ANALYZED',flush=True);break
        if a.once:break
    except Exception as e:
        print(time.strftime('%F %T'),'WATCH_ERROR',repr(e),flush=True)
        atomic_json(a.root/'watch_error.json',dict(time=time.time(),error=repr(e)))
        if a.once:raise
    time.sleep(a.interval)
