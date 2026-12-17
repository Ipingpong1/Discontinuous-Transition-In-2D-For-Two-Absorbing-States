"""Dependency-aware Slurm worker with persistent NFS-safe completion claims."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import re
import struct
import subprocess
import sys
import time
import traceback
import numpy as np
import carve
from common import atomic_json, ftab
from reduce_micro import reduce
from dispatch import try_claim,release_claim

HERE = Path(__file__).resolve().parent
stop = False
child = None


def signal_stop(signum, frame):
    global stop
    stop = True
    if child and child.poll() is None:
        child.terminate()


def log(*args):
    print(time.strftime('%F %T'), *args, flush=True)


def run(cmd, env, logfile):
    global child
    with open(logfile,'a') as f:
        child = subprocess.Popen(list(map(str,cmd)),env=env,stdout=f,stderr=subprocess.STDOUT)
        rc = child.wait()
    child = None
    if rc:
        raise RuntimeError(f'command failed ({rc}); see {logfile}')


def prepare(task, root, path):
    magic,g,_=carve.read(root/'out'/task['parent']/'final.ckpt')
    L=task['L']
    assert g.shape==(L,L)
    geometry=task['geometry']
    # Match complement partners across parent seeds and use both front axes.
    absorbing=task.get('parent_id',0)%2
    if geometry=='front':
        if (task.get('parent_id',0)//2)%2:
            g[:,L//4:3*L//4]=absorbing
        else:
            g[L//4:3*L//4,:]=absorbing
    elif geometry in ('drop','active_drop'):
        yy,xx=np.ogrid[:L,:L]
        disk=(xx-L/2)**2+(yy-L/2)**2<=task['R']**2
        if geometry=='drop':
            g[disk]=absorbing
        else:
            g[~disk]=absorbing
    carve.write(path,magic,g,0)


def recover_complete_output(task,root,dest,env):
    """Finish a valid result whose worker stopped before committing done.json."""
    if task['kind'] not in ('parent','evolve'):return False
    if not (dest/'series.txt').exists() or not (dest/'final.ckpt').exists():return False
    text=(dest/'series.txt').read_text();T=round(task['tau']/task['r'])
    final=re.findall(r'^# done t_end (\d+) absorbed (\d+)',text,re.M)
    if not final or int(final[-1][0])!=T:return False
    header=re.search(r'^# Lx (\d+) Ly (\d+) T (\d+) seed (\d+)',text,re.M)
    if not header or tuple(map(int,header.groups()))!=(task['L'],task['L'],T,task['seed']):return False
    table=re.search(r'^# ftab (.+)$',text,re.M)
    if not table or table[1]!=ftab(task['q'],task['r']):return False
    with (dest/'final.ckpt').open('rb') as f:header=f.read(32)
    if len(header)!=32 or struct.unpack('<QQQ',header[8:])!=(task['L'],task['L'],T):return False
    if (dest/'final.ckpt').stat().st_size!=32+task['L']**2//8:return False
    protocol=re.findall(r'synchrony mechanism: refresh=([0-9.eE+-]+)',(dest/'run.log').read_text())
    if not protocol or any(abs(float(x)-task['refresh'])>1e-12 for x in protocol):return False
    series=np.atleast_2d(np.loadtxt(dest/'series.txt'))
    if not np.isfinite(series).all() or not np.all(np.diff(series[:,0])>0) or series[-1,0]!=T:return False
    if task['kind']=='evolve':
        if (dest/'states.snap').exists():
            run([sys.executable,HERE/'blockmap.py',dest/'states.snap','--L',task['L'],'--block',32,'--delete'],env,dest/'run.log')
        if not (dest/'states.blk.npz').exists():
            raise RuntimeError('Completed evolution lacks required snapshots; explicit recovery is needed')
        with np.load(dest/'states.blk.npz') as data:
            if int(data['L'])!=task['L'] or data['t'][0]!=0 or data['t'][-1]!=T or not np.all(np.diff(data['t'])>0):
                raise RuntimeError('Completed evolution has incomplete snapshot coverage')
    (dest/'restart.ckpt').unlink(missing_ok=True)
    log('RECOVER_COMPLETE_OUTPUT',task['id'])
    return True


def execute(task, root, build):
    dest=root/'out'/task['id']; dest.mkdir(parents=True,exist_ok=True)
    existing=dest/'task.json'
    if existing.exists() and json.loads(existing.read_text())!=task:
        raise RuntimeError('Existing output has different task parameters; refusing to reuse it')
    env=dict(os.environ,DNSIM_REFRESH=str(task['refresh']))
    env.pop('DNSIM_COLORED_ZERO',None)
    if existing.exists() and recover_complete_output(task,root,dest,env):return
    atomic_json(dest/'task.json',task)
    if task['kind']=='fit':
        run([sys.executable,HERE/'fit_closure.py','--manifest',root/'manifest.jsonl','--root',root],env,dest/'run.log')
        return
    initial=dest/'initial.ckpt'
    if task.get('parent') and not initial.exists():
        prepare(task,root,initial)
    if task['kind']=='micro':
        binary=dest/'clones.bin'
        run([build/'micro',initial,binary,task['q'],task['r'],task['clones'],task['seed']],env,dest/'run.log')
        reduce(binary,dest/'micro.npz',task['q'],task['r'],task['refresh'])
        binary.unlink()
        return
    T=round(task['tau']/task['r'])
    every=max(1,T//100)
    cmd=[build/'dnsim_gpu','--L',task['L'],'--T',T,'--seed',task['seed'],
         '--ftab',ftab(task['q'],task['r']),'--ppd',task.get('ppd',0),'--every',every,
         '--out',dest/'series.txt','--ckpt',dest/'restart.ckpt','--ckpt-every',max(1,T//10),
         '--resume','--save',dest/'final.ckpt']
    if task.get('parent'):
        cmd += ['--load',initial]
    if task['kind']!='parent':
        cmd += ['--snap',dest/'states.snap','--snap-every',max(1,T//task.get('frames',40))]
    run(cmd,env,dest/'run.log')
    if '# done' not in (dest/'series.txt').read_text()[-1000:]:
        raise RuntimeError('simulator did not report completion')
    if task['kind']!='parent':
        run([sys.executable,HERE/'blockmap.py',dest/'states.snap','--L',task['L'],'--block',32,'--delete'],
            env,dest/'run.log')
    # Final checkpoint is sufficient for subsequent dependencies; retain initial
    # and compact measurements for reproducibility without duplicate restarts.
    (dest/'restart.ckpt').unlink(missing_ok=True)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('--build',type=Path,required=True)
    ap.add_argument('--budget',type=float,default=82000)
    ap.add_argument('--experiments',default='1,2,3,4')
    ap.add_argument('--roles',help='Optional comma-separated roles for a bounded experimental stage')
    a=ap.parse_args(); root=a.root.resolve(); build=a.build.resolve()
    for p in ('out','locks','done','failed','claims'):
        (root/p).mkdir(parents=True,exist_ok=True)
    log('WORKER_CLAIMS_V1',f"job={os.environ.get('SLURM_JOB_ID')}",f'pid={os.getpid()}',f'root={root}')
    tasks=[json.loads(x) for x in (root/'manifest.jsonl').read_text().splitlines()]
    allowed=set(map(int,a.experiments.split(',')))
    tasks=[t for t in tasks if t['experiment'] in allowed]
    if a.roles:
        roles=set(a.roles.split(','));tasks=[t for t in tasks if t.get('role') in roles]
        if not tasks:raise ValueError('No manifest tasks match the requested roles')
    start=time.monotonic()
    for sig in (signal.SIGUSR1,signal.SIGTERM,signal.SIGINT):
        signal.signal(sig,signal_stop)
    while not stop and time.monotonic()-start<a.budget:
        remaining=0; worked=False
        for task in tasks:
            name=task['id']; marker=root/'done'/f'{name}.json'
            if marker.exists():
                continue
            remaining+=1
            if (root/'failed'/f'{name}.json').exists():
                continue
            if not all((root/'done'/f'{d}.json').exists() for d in task['deps']):
                continue
            with open(root/'locks'/name,'a+') as lock:
                try:
                    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                if marker.exists():
                    continue
                owner=dict(job=os.environ.get('SLURM_JOB_ID'),pid=os.getpid(),started=time.time(),
                           task_sha256=hashlib.sha256(json.dumps(task,sort_keys=True).encode()).hexdigest())
                if not try_claim(root,name,owner):continue
                lock.seek(0); lock.truncate(); lock.write(json.dumps(owner));lock.flush()
                keep_claim=False
                began=time.monotonic(); log('START',name)
                try:
                    execute(task,root,build)
                    if stop:
                        break
                    fingerprint=hashlib.sha256(json.dumps(task,sort_keys=True).encode()).hexdigest()
                    atomic_json(marker,dict(id=name,seconds=time.monotonic()-began,completed=time.time(),
                                            task_sha256=fingerprint,job=os.environ.get('SLURM_JOB_ID')))
                    keep_claim=True
                    log('DONE',name,round(time.monotonic()-began,2))
                except Exception:
                    if stop:
                        break
                    error=traceback.format_exc(); log('FAILED',name,error)
                    atomic_json(root/'failed'/f'{name}.json',dict(id=name,error=error,time=time.time()))
                    keep_claim=True
                    # Fail visibly, leave dependent tasks blocked, no success marker.
                    return 1
                finally:
                    if not keep_claim:release_claim(root,name)
                worked=True
            # Revisit newly released holdouts immediately after the prediction
            # gate, before proceeding to long evolution tasks later in the list.
            if task['kind']=='fit':
                break
            if stop or time.monotonic()-start>=a.budget:
                break
        if not remaining:
            log('ALL_SELECTED_TASKS_COMPLETE');return 0
        if not worked and not stop:
            if list((root/'failed').glob('*.json')):
                log('BLOCKED_BY_FAILED_TASK');return 1
            time.sleep(10)
    log('WORKER_STOPPED');return 0


if __name__=='__main__':
    sys.exit(main())
