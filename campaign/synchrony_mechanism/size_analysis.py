"""Separate size effects from paired aging effects in the confirmation stage."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import front_widths,front_fitting_mask,reference_screen,coarse_spin_stats,interval
from common import atomic_json


def truncate_series(series,r,horizon):
    data=series.copy();data[:,0]*=r
    assert data[-1,0]>=horizon-1.,'Requested horizon exceeds the simulation'
    before=data[data[:,0]<horizon]
    endpoint=np.array([horizon]+[np.interp(horizon,data[:,0],data[:,j]) for j in range(1,data.shape[1])])
    return np.vstack((before,endpoint))


def independent_difference(low,high):
    low=np.asarray(low,float);high=np.asarray(high,float);rng=np.random.default_rng(20261124)
    delta=high[rng.integers(len(high),size=(4000,len(high)))].mean(axis=1)-low[rng.integers(len(low),size=(4000,len(low)))].mean(axis=1)
    return dict(mean=float(high.mean()-low.mean()),ci95=np.quantile(delta,[.025,.975]).tolist(),
                lower_size_parents=len(low),higher_size_parents=len(high))


def analyze(root):
    root=Path(root);tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    tasks=[t for t in tasks if t.get('role')=='front_size_confirmation']
    design=json.loads((root/'design.json').read_text());horizons=design['observation_horizons']
    controls={(t['L'],t['parent_id']):t for t in tasks if t['kind']=='evolve' and t['geometry']=='bulk'}
    fronts=[t for t in tasks if t['kind']=='evolve' and t['geometry']=='front']
    expected=defaultdict(set)
    for t in fronts:expected[t['L']].add(t['parent_id'])
    rows=[]
    for task in fronts:
        control=controls[task['L'],task['parent_id']]
        if not all((root/'done'/f"{t['id']}.json").exists() for t in (task,control)):continue
        cs=np.loadtxt(root/'out'/control['id']/'series.txt')
        with np.load(root/'out'/task['id']/'states.blk.npz') as maps:
            block=int(maps['block']);times=maps['t']*task['r'];density=maps['bond'].astype(float)/(2*block*block)
        with np.load(root/'out'/control['id']/'states.blk.npz') as maps:
            bulk_times=maps['t']*task['r'];ones=maps['ones'].copy();bulk_block=int(maps['block'])
        for horizon in horizons:
            short=truncate_series(cs,task['r'],horizon);screen=reference_screen(short)
            stop=int(np.argmin(abs(times-horizon)))+1;t=times[:stop]
            axis=1 if (task['parent_id']//2)%2 else 0;L=task['L']
            width,_,_=front_widths(density[:stop],L,axis,t,(short[:,0],short[:,2]))
            mask=front_fitting_mask(width,t,L)
            velocity=float(np.polyfit(t[mask],width[mask],1)[0]/2) if mask.sum()>=8 else None
            tail=short[short[:,0]>=.75*horizon];avg=float(np.sum((tail[1:,2]+tail[:-1,2])*np.diff(tail[:,0])/2)/(tail[-1,0]-tail[0,0]))
            k=int(np.argmin(abs(bulk_times-horizon)))
            spatial=coarse_spin_stats(ones[k:k+1],bulk_block,(128,256,512,1024))
            block_m2=spatial['block_m2'].get('1024')
            rows.append(dict(id=task['id'],parent=task['parent_id'],L=L,r=task['r'],q=task['q'],horizon=horizon,
                velocity=velocity,fit_points=int(mask.sum()),control_screen=screen,
                eligible=bool(screen['eligible'] and velocity is not None),bulk_density=avg,
                global_m2=float(spatial['global_m'][0]**2),block_m2_1024=float(block_m2[0]) if block_m2 else None,
                map_horizon=float(t[-1]),bulk_map_horizon=float(bulk_times[k])))
    groups=defaultdict(list)
    for row in rows:groups[row['L'],row['horizon']].append(row)
    summary=[]
    for L,parents in sorted(expected.items()):
        for horizon in horizons:
            group=groups[L,horizon];complete={x['parent'] for x in group}==parents
            eligible=complete and all(x['eligible'] for x in group)
            record=dict(L=L,horizon=horizon,expected=len(parents),completed=len(group),complete=complete,
                        front_group_eligible=eligible,control_screens_passing=sum(x['control_screen']['eligible'] for x in group))
            if complete:
                for field in ('bulk_density','global_m2','block_m2_1024'):
                    record[field]=interval([x[field] for x in group]) if all(x[field] is not None for x in group) else None
                record['velocity']=interval([x['velocity'] for x in group]) if eligible else None
            summary.append(record)
    by={(x['L'],x['horizon']):x for x in summary};sizes=sorted(expected);size_comparisons=[];aging=[]
    for horizon in horizons:
        for low,high in zip(sizes,sizes[1:]):
            if not all(by[L,horizon]['complete'] for L in (low,high)):continue
            record=dict(horizon=horizon,lower_size=low,higher_size=high,comparisons={})
            for field in ('velocity','bulk_density','global_m2','block_m2_1024'):
                if field=='velocity' and not all(by[L,horizon]['front_group_eligible'] for L in (low,high)):continue
                a=[x[field] for x in groups[low,horizon]];b=[x[field] for x in groups[high,horizon]]
                if all(v is not None for v in a+b):record['comparisons'][field]=independent_difference(a,b)
            size_comparisons.append(record)
    for L in sizes:
        for early,late in zip(horizons,horizons[1:]):
            if not all(by[L,h]['complete'] for h in (early,late)):continue
            a={x['parent']:x for x in groups[L,early]};b={x['parent']:x for x in groups[L,late]}
            record=dict(L=L,early_horizon=early,late_horizon=late,paired_changes={})
            for field in ('velocity','bulk_density','global_m2','block_m2_1024'):
                if field=='velocity' and not all(by[L,h]['front_group_eligible'] for h in (early,late)):continue
                if all(a[p][field] is not None and b[p][field] is not None for p in a):
                    record['paired_changes'][field]=interval([b[p][field]-a[p][field] for p in sorted(a)])
            aging.append(record)
    out=root/'analysis';out.mkdir(exist_ok=True)
    atomic_json(out/'size_confirmation.json',dict(rows=rows,groups=summary,size_comparisons=size_comparisons,paired_aging=aging,
        notes=['Size comparisons resample independent parent sets; equal parent numbers across sizes are not paired.',
               'Observation horizons use the same parent trajectory and are compared as paired changes.',
               'All planned parents must finish before a group is summarized; velocity requires every matched background and front to pass.',
               'Bulk density averages the final quarter of each horizon; map times use the nearest saved snapshot and are recorded explicitly.',
               'A fixed interpolated q need not remain the coexistence point at another size or duration.']))
    if any(g['complete'] for g in summary):
        fig,axes=plt.subplots(2,2,figsize=(9,7))
        for ax,field,label in zip(axes.ravel(),('velocity','bulk_density','global_m2','block_m2_1024'),
                ('Absorbing-front velocity','Late-quarter bond activity','Global magnetization squared','Block magnetization squared (1024)')):
            for horizon in horizons:
                selected=[g for g in summary if g['horizon']==horizon and g['complete'] and g.get(field)]
                if not selected:continue
                x=[g['L'] for g in selected];y=np.array([g[field]['mean'] for g in selected]);ci=np.array([g[field]['ci95'] for g in selected])
                ax.errorbar(x,y,yerr=np.maximum(0,np.stack([y-ci[:,0],ci[:,1]-y])),marker='o',label=f'τ={horizon:g}')
            ax.set_xscale('log',base=2);ax.set(xlabel='L',ylabel=label);ax.grid(alpha=.2);ax.legend(fontsize=8)
        axes[0,0].axhline(0,color='gray',lw=.8);fig.suptitle(f"Independent size test: r={design['r']}, q={design['q']}; parent intervals")
        fig.tight_layout();folder=out/'figures';folder.mkdir(exist_ok=True)
        for ext in ('png','pdf'):fig.savefig(folder/f'size_confirmation.{ext}',dpi=160)
        plt.close(fig)
    print('SIZE_CONFIRMATION',sum(g['complete'] for g in summary),'/',len(summary),'complete size/horizon groups')


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    analyze(ap.parse_args().root)
