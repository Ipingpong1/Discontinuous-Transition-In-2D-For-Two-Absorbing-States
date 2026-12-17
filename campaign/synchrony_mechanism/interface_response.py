"""Separate seeded-interface responses from the active bulk in short clones.

Regions are fixed geometrically before looking at trajectories. Uncertainty is
over independent parents; blocks and clone descendants are not replicates.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from common import atomic_json


def regions(task,b,width):
    L=task['L'];coords=(np.arange(L//b)+.5)*b
    yy,xx=np.meshgrid(coords,coords,indexing='ij')
    if task['geometry']=='bulk':return {'bulk':np.ones_like(xx,dtype=bool)}
    if task['geometry']=='front':
        coordinate=xx if (task['parent_id']//2)%2 else yy
        inside=(coordinate>L/4)&(coordinate<3*L/4)
        distance=np.minimum(abs(coordinate-L/4),abs(coordinate-3*L/4))
    elif task['geometry']=='drop':
        radial=np.hypot(xx-L/2,yy-L/2)-task['R']
        inside=radial<0;distance=abs(radial)
    else:raise ValueError(task['geometry'])
    return dict(boundary=distance<=width,active_bulk=(~inside)&(distance>width),
                absorbing_bulk=inside&(distance>width))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();root=a.root
    tasks=[json.loads(x) for x in (root/'manifest.jsonl').read_text().splitlines()]
    lookup={t['id']:t for t in tasks}
    rows=[];spatial=[]
    for task in tasks:
        if task['kind']!='micro' or not (root/'done'/f"{task['id']}.json").exists():continue
        source_r=lookup[task['parent']]['r']
        b=32;sign=2*(task['parent_id']%2)-1
        with np.load(root/'out'/task['id']/'micro.npz') as d:
            initial=d[f'initial_{b}'];delta=d[f'delta_{b}'];cov=d[f'cov_{b}']
            for nominal in (0,8,32,128):
                k=0 if nominal==0 else int(np.argmin(abs(d['tau']-nominal)))
                tau=float(d['tau'][k]);nblocks=initial[0].size
                global_variance=float(d['global_values'][:,k,0].var(ddof=1)/tau)
                independent_variance=float(cov[k,0].sum()/nblocks**2/tau)
                spatial.append(dict(id=task['id'],parent=task['parent_id'],source_r=source_r,
                    q=task['q'],r=task['r'],refresh=task['refresh'],geometry=task['geometry'],
                    nominal_lag=nominal,actual_lag=tau,global_variance=global_variance,
                    independent_block_variance=independent_variance,
                    cross_block_covariance_sum=global_variance-independent_variance))
                for width in ((0,) if task['geometry']=='bulk' else (64,128)):
                    for region,mask in regions(task,b,width).items():
                        if not mask.any():continue
                        if region=='absorbing_bulk':
                            assert np.all(initial[0][mask]==sign), 'Geometry mask is not in the seeded absorbing interior'
                        rows.append(dict(id=task['id'],parent=task['parent_id'],source_r=source_r,q=task['q'],
                            r=task['r'],refresh=task['refresh'],geometry=task['geometry'],region=region,
                            block=b,width=width,nominal_lag=nominal,actual_lag=tau,blocks=int(mask.sum()),
                            activity_initial=float(initial[1][mask].mean()),
                            activity_drift=float(delta[k,1][mask].mean()/tau),
                            magnetization_drift=float(delta[k,0][mask].mean()/tau),
                            aligned_m_drift=float(sign*delta[k,0][mask].mean()/tau) if region!='bulk' else None,
                            mean_block_m_variance=float(cov[k,0][mask].mean()/tau)))
    # Paired refresh contrasts: lambda=1 vs the original lambda=0, both r=1.
    key=lambda x:tuple(x[k] for k in ('parent','q','geometry','region','width','nominal_lag'))
    parallel={key(x):x for x in rows if x['r']==1 and x['refresh']==0}
    pairs=[]
    for row in rows:
        ref=parallel.get(key(row))
        if row['r']!=1 or row['refresh']!=1 or ref is None:continue
        pairs.append(dict(row,activity_drift_difference=row['activity_drift']-ref['activity_drift'],
                          variance_difference=row['mean_block_m_variance']-ref['mean_block_m_variance']))
    summary=[];groups=defaultdict(list)
    keys=('source_r','q','geometry','region','width','nominal_lag')
    for row in pairs:groups[tuple(row[k] for k in keys)].append(row)
    for group,items in sorted(groups.items()):
        assert len({x['parent'] for x in items})==len(items)
        entry=dict(zip(keys,group),parents=len(items))
        for measure in ('activity_drift_difference','variance_difference'):
            x=np.array([r[measure] for r in items])
            entry[measure]=dict(mean=float(x.mean()),sem=float(x.std(ddof=1)/np.sqrt(len(x))) if len(x)>1 else None)
        summary.append(entry)
    out=root/'analysis';out.mkdir(exist_ok=True)
    atomic_json(out/'interface_responses.json',dict(rows=rows,paired_refresh_contrasts=summary,spatial_noise=spatial,
        interpretation='Exploratory region-resolved responses. Nominal lag 0 denotes one sweep, of duration r. Later lags use the actual rounded physical duration. Variance is mean individual-block variance, not variance of a regional average.'))
    print('Interface-response rows',len(rows),'paired contrasts',len(summary))


if __name__=='__main__':main()
