"""Write a separate immutable bulk/front refinement after observing a bracket.

At L=4096 this reuses the exact completed broad-scan parent tasks. At a new
size it generates independent parents instead of tiling existing configurations.
It does not copy data, submit jobs, or infer a phase boundary from a scan.
"""
import argparse
import hashlib
import json
from pathlib import Path
from common import atomic_json,seed

HERE=Path(__file__).resolve().parent


def make_tasks(source,refresh,qs,L,parents,tau,tag):
    tasks=[];reused=[]
    for p in range(parents):
        matches=[t for t in source if t['kind']=='parent' and t['experiment']==2
                 and t['refresh']==refresh and t['L']==L and t['parent_id']==p]
        if matches:
            assert len(matches)==1
            parent=dict(matches[0]);reused.append(parent['id'])
        else:
            name=f'{tag}_parent_l{refresh:g}_L{L}_p{p}'
            parent=dict(id=name,experiment=2,kind='parent',seed=seed(name),deps=[],
                        r=1.,refresh=refresh,q=.065,L=L,tau=300000,
                        geometry='bulk',role='refresh_refinement',parent_id=p)
        tasks.append(parent)
        for q in sorted(qs):
            for geometry in ('bulk','front'):
                name=f'{tag}_l{refresh:g}_L{L}_q{q:.7f}_{geometry}_p{p}'
                tasks.append(dict(parent,id=name,kind='evolve',seed=seed(name),q=q,
                                  parent=parent['id'],deps=[parent['id']],tau=tau,
                                  geometry=geometry,frames=80,ppd=10,
                                  role='refresh_refinement'))
    ids={t['id'] for t in tasks}
    assert len(ids)==len(tasks)
    assert all(d in ids for t in tasks for d in t['deps'])
    priority={'parent':0,'evolve':1}
    tasks.sort(key=lambda t:(priority[t['kind']],t['q'],t['geometry'],t['parent_id']))
    return tasks,reused


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,default=HERE/'campaign.jsonl')
    ap.add_argument('--refresh',type=float,required=True)
    ap.add_argument('--q',type=float,nargs='+',required=True)
    ap.add_argument('--L',type=int,default=4096)
    ap.add_argument('--parents',type=int,default=4)
    ap.add_argument('--tau',type=int,default=2000000)
    ap.add_argument('--tag',required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--rationale',required=True)
    a=ap.parse_args()
    assert 0<=a.refresh<=1 and a.L>=128 and a.L%128==0
    assert a.parents>=4 and a.tau>0 and all(0<=q<.1 for q in a.q)
    assert a.tag and all(c.isalnum() or c=='_' for c in a.tag)
    a.out.mkdir(parents=True,exist_ok=True)
    if (a.out/'manifest.jsonl').exists():raise FileExistsError('Existing stage manifest is immutable')
    source=[json.loads(line) for line in a.source.read_text().splitlines()]
    tasks,reused=make_tasks(source,a.refresh,a.q,a.L,a.parents,a.tau,a.tag)
    payload=''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks)
    with (a.out/'manifest.jsonl').open('x') as f:f.write(payload)
    atomic_json(a.out/'design.json',dict(rationale=a.rationale,source_manifest_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),
                manifest_sha256=hashlib.sha256(payload.encode()).hexdigest(),reused_parents=reused,
                total_tasks=len(tasks),new_evolution_tasks=sum(t['kind']=='evolve' for t in tasks),
                new_parent_tasks=sum(t['kind']=='parent' and t['id'] not in reused for t in tasks),
                caveat='An adaptive scan locates a useful boundary bracket; it does not itself establish transition order.'))
    print(json.dumps(dict(tasks=len(tasks),reused_parents=len(reused),out=str(a.out))))


if __name__=='__main__':main()
