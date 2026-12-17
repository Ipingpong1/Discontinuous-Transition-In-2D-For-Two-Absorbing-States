"""Audit completed task identities and recorded simulation parameters.

This checks provenance and output coverage, not the scientific interpretation.
Use --require-complete for the final audit; partial audits report missing tasks.
Large checkpoints are deliberately not transferred by the watcher and require
a separate remote header/build check before final completion.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import numpy as np
from common import atomic_json,ftab


def audit(root):
    manifest=root/'manifest.jsonl'
    tasks=[json.loads(line) for line in manifest.read_text().splitlines()]
    names={t['id'] for t in tasks};issues=[];checked=[];jobs=set()
    assert len(names)==len(tasks),'Duplicate task identifiers'
    markers={p.stem:p for p in (root/'done').glob('*.json')}
    for extra in sorted(set(markers)-names):issues.append(dict(id=extra,error='Unknown completion marker'))
    for t in tasks:
        name=t['id']
        if name not in markers:continue
        try:
            done=json.loads(markers[name].read_text())
            assert done['id']==name,'Completion identifier mismatch'
            expected=hashlib.sha256(json.dumps(t,sort_keys=True).encode()).hexdigest()
            assert done['task_sha256']==expected,'Completion task hash mismatch'
            folder=root/'out'/name
            assert json.loads((folder/'task.json').read_text())==t,'Recorded task parameters mismatch'
            assert all(d in markers for d in t['deps']),'A completed dependency is missing'
            if done.get('job'):jobs.add(str(done['job']))
            if t['kind']=='micro':
                with np.load(folder/'micro.npz') as data:
                    for k in ('L','clones'):assert int(data[k])==t[k],f'Micro {k} mismatch'
                    for k in ('q','r','refresh'):assert np.isclose(float(data[k]),t[k],rtol=0,atol=1e-14),f'Micro {k} mismatch'
                    assert np.all(np.diff(data['times'])>0),'Micro times not increasing'
                    assert np.allclose(data['tau'],data['times']*t['r']),'Micro time units mismatch'
            elif t['kind']=='fit':
                frozen=json.loads((folder/'freeze.json').read_text())
                assert hashlib.sha256((folder/'model.npz').read_bytes()).hexdigest()==frozen['model_sha256'],'Frozen model hash mismatch'
                for held,digest in frozen['heldout_predictions'].items():
                    assert hashlib.sha256((root/'out'/held/'prediction.npz').read_bytes()).hexdigest()==digest,f'Frozen prediction hash mismatch: {held}'
            else:
                text=(folder/'series.txt').read_text()
                header=re.search(r'^# Lx (\d+) Ly (\d+) T (\d+) seed (\d+)',text,re.M)
                assert header,'Missing simulation header'
                Lx,Ly,T,seed=map(int,header.groups())
                assert (Lx,Ly,T,seed)==(t['L'],t['L'],round(t['tau']/t['r']),t['seed']),'Size, duration or seed mismatch'
                recorded=re.search(r'^# ftab (.+)$',text,re.M)
                assert recorded and recorded[1]==ftab(t['q'],t['r']),'Recorded flip probabilities mismatch'
                end=re.search(r'^# done t_end (\d+) absorbed (\d+)',text,re.M)
                assert end,'Missing simulator completion record'
                end_t,absorbed=map(int,end.groups())
                assert end_t==T or absorbed==1,'Simulation ended before requested duration'
                data=np.atleast_2d(np.loadtxt(folder/'series.txt'))
                assert np.all(np.diff(data[:,0])>0),'Series times not increasing'
                assert data[-1,0]==end_t,'Series end time mismatch'
                assert np.isfinite(data).all(),'Nonfinite series values'
                assert np.all((data[:,1:]>=0)&(data[:,1:]<=1)),'Observable outside probability bounds'
                refresh=re.findall(r'synchrony mechanism: refresh=([0-9.eE+-]+)',(folder/'run.log').read_text())
                assert refresh and all(abs(float(x)-t['refresh'])<1e-12 for x in refresh),'Recorded refresh protocol mismatch'
                if t['kind']=='evolve':
                    with np.load(folder/'states.blk.npz') as maps:
                        assert int(maps['L'])==t['L'],'Block-map lattice size mismatch'
                        assert np.all(np.diff(maps['t'])>0),'Map times not increasing'
                        assert maps['t'][0]==0 and maps['t'][-1]==end_t,'Map coverage incomplete'
            checked.append(name)
        except Exception as exc:issues.append(dict(id=name,error=str(exc)))
    missing=sorted(names-set(markers))
    failed=sorted(p.stem for p in (root/'failed').glob('*.json'))
    analysis=root/'analysis/results.json'
    analyzed=json.loads(analysis.read_text())['completed'] if analysis.exists() else 0
    return dict(manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
                total=len(tasks),completed_markers=len(markers),verified_completed=len(checked),
                missing=missing,failed=failed,issues=issues,analyzed=analyzed,jobs=sorted(jobs),
                all_outputs_verified=not missing and not failed and not issues and analyzed==len(tasks),
                scope='Compact output identity, parameters and coverage only; final remote checkpoint/build checks and scientific review are separate.')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('--require-complete',action='store_true');a=ap.parse_args()
    report=audit(a.root);out=a.root/'analysis';out.mkdir(exist_ok=True)
    atomic_json(out/'output_audit.json',report)
    print(json.dumps({k:report[k] for k in ('total','completed_markers','verified_completed','failed','issues','analyzed','all_outputs_verified')}))
    if report['issues'] or report['failed'] or (a.require_complete and not report['all_outputs_verified']):raise SystemExit(1)


if __name__=='__main__':main()
