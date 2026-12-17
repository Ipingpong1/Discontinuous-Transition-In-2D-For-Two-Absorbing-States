"""Finite-lag fluctuations of the equimolar half-band-width proxy.

This measures a collective density-based displacement proxy, not individual
interface heights or a white-noise diffusion coefficient. Density-reference
sensitivity and the bias from detrending finite trajectories remain explicit.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import front_widths,front_fitting_mask,interval
from common import atomic_json


def detrended_msd(times,position):
    t=np.asarray(times,float);x=np.asarray(position,float)
    assert len(t)==len(x) and len(t)>=8 and np.all(np.diff(t)>0)
    # Integer sweep counts can add a final snapshot only a few sweeps after
    # the last periodic snapshot. Do not treat that as a full-cadence increment.
    cadence=float(np.median(np.diff(t)));keep=[0]
    for i in range(1,len(t)):
        if t[i]-t[keep[-1]]>=.5*cadence:keep.append(i)
    discarded=[float(t[i]) for i in range(len(t)) if i not in keep]
    t=t[keep];x=x[keep]
    slope,intercept=np.polyfit(t-t[0],x,1)
    residual=x-(slope*(t-t[0])+intercept)
    rows=[]
    for steps in (1,2,4,8,16):
        if steps>len(t)//4:continue
        lag=t[steps:]-t[:-steps]
        rows.append(dict(steps=steps,pairs=len(lag),lag=float(lag.mean()),
                         lag_range=[float(lag.min()),float(lag.max())],
                         msd=float(np.mean((residual[steps:]-residual[:-steps])**2))))
    return dict(drift=float(slope),residual_variance=float(np.var(residual)),increments=rows,
                median_cadence=cadence,retained_points=len(t),discarded_short_gap_times=discarded)


def analyze(root):
    root=Path(root)
    planned=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    complete=[t for t in planned if (root/'done'/f"{t['id']}.json").exists()]
    primary=json.loads((root/'analysis/results.json').read_text())['macro']
    accepted={(g['r'],g['refresh'],g['q'],g['L']) for g in primary['front_screen_groups'] if g['eligible']}
    controls={(t.get('parent'),t['q']):t for t in complete if t['kind']=='evolve' and t['geometry']=='bulk'}
    rows=[]
    for task in complete:
        if task['kind']!='evolve' or task['geometry']!='front' or (task['r'],task['refresh'],task['q'],task['L']) not in accepted:continue
        control=controls[task['parent'],task['q']]
        cs=np.loadtxt(root/'out'/control['id']/'series.txt');ct=cs[:,0]*task['r']
        tail=ct>=ct[-1]/2;tt=ct[tail];rr=cs[tail,2]
        average=float(np.sum((rr[1:]+rr[:-1])*np.diff(tt)/2)/(tt[-1]-tt[0]))
        with np.load(root/'out'/task['id']/'states.blk.npz') as maps:
            block=int(maps['block']);t=maps['t']*task['r'];density=maps['bond'].astype(float)/(2*block*block)
        axis=1 if (task['parent_id']//2)%2 else 0;L=task['L']
        paired,_,_=front_widths(density,L,axis,t,(ct,cs[:,2]))
        constant,_,_=front_widths(density,L,axis,t,(ct,np.full(len(ct),average)))
        local,_,_=front_widths(density,L,axis,t)
        mask=front_fitting_mask(paired,t,L);indices=np.flatnonzero(mask)
        # Gaps change the meaning of a frame lag; retain the case as excluded.
        contiguous=len(indices)>=8 and np.all(np.diff(indices)==1)
        row=dict(id=task['id'],parent=task['parent_id'],r=task['r'],refresh=task['refresh'],q=task['q'],L=L,
                 contiguous_primary_window=bool(contiguous),points=len(indices),methods={})
        if contiguous:
            row['window']=[float(t[indices[0]]),float(t[indices[-1]])]
            for name,width in (('paired_time',paired),('paired_constant',constant),('local_far_field',local)):
                row['methods'][name]=detrended_msd(t[mask],width[mask]/2) if np.isfinite(width[mask]).all() else None
        rows.append(row)
    groups=defaultdict(list)
    for row in rows:groups[row['r'],row['refresh'],row['q'],row['L']].append(row)
    summary=[]
    for (r,refresh,q,L),group in sorted(groups.items()):
        eligible=all(row['contiguous_primary_window'] and all(row['methods'].values()) for row in group)
        record=dict(r=r,refresh=refresh,q=q,L=L,parents=len(group),all_windows_usable=eligible,methods={})
        if eligible:
            for method in ('paired_time','paired_constant','local_far_field'):
                common=set.intersection(*[{v['steps'] for v in row['methods'][method]['increments']} for row in group])
                values=[]
                for steps in sorted(common):
                    parts=[next(v for v in row['methods'][method]['increments'] if v['steps']==steps) for row in group]
                    values.append(dict(steps=steps,lag=float(np.mean([p['lag'] for p in parts])),msd=interval([p['msd'] for p in parts])))
                record['methods'][method]=values
        summary.append(record)
    out=root/'analysis';atomic_json(out/'front_fluctuations.json',dict(rows=rows,groups=summary,notes=[
        'Position proxy is half of the equimolar absorbing-band width; it combines two interfaces and density fluctuations.',
        'Only complete groups passing the original front/background screen are considered; all parents must have contiguous usable windows.',
        'Each reference uses the same primary fitting window and has its own linear drift removed.',
        'Snapshots separated by less than half the median cadence are omitted from the fluctuation diagnostic, preventing an extra nearly coincident final snapshot from counting as a full-lag increment.',
        'Finite-trajectory detrending biases long-lag MSD; no diffusion coefficient or white-noise amplitude is inferred.',
        'Matched-control density noise and local-reference contamination can affect the fluctuations even when velocity signs agree.',
        'Error intervals resample parents, not overlapping increments. These diagnostics are exploratory.']))
    good=[g for g in summary if g['all_windows_usable']];generated=[]
    if good:
        fig,axes=plt.subplots(1,len(good),figsize=(3.4*len(good),3.6),squeeze=False)
        for ax,group in zip(axes.ravel(),good):
            for method,label in (('paired_time','Time-dependent control'),('paired_constant','Constant control'),('local_far_field','Local far field')):
                vals=group['methods'][method];x=[v['lag'] for v in vals];y=np.array([v['msd']['mean'] for v in vals]);ci=np.array([v['msd']['ci95'] for v in vals])
                ax.errorbar(x,y,yerr=np.maximum(0,np.stack([y-ci[:,0],ci[:,1]-y])),marker='o',ms=3,label=label)
            ax.set(xscale='log',yscale='log',xlabel='Physical lag',ylabel='Detrended displacement MSD (sites²)',
                   title=f"r={group['r']:g}, q={group['q']:.6g}\nL={group['L']}, {group['parents']} parents")
            ax.grid(alpha=.2)
        axes[0,0].legend(fontsize=6);fig.suptitle('Density-based band fluctuations; not a diffusion-coefficient estimate',fontsize=10)
        fig.tight_layout();folder=out/'figures';folder.mkdir(exist_ok=True)
        for ext in ('png','pdf'):fig.savefig(folder/f'front_fluctuations.{ext}',dpi=160)
        plt.close(fig);generated.append('front_fluctuations')
    print('FRONT_FLUCTUATIONS',len(good),'usable groups;',len(rows),'fronts')
    return generated


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    analyze(ap.parse_args().root)
