"""Spatial ordering diagnostics from existing compact bulk maps.

The reported 1/e crossing is a descriptive length of the block-smoothed,
instantaneously centered radial correlation. It is not a thermodynamic
correlation length, and its finite-box/global-mode bias is retained explicitly.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json


def covariance(field):
    centered=np.asarray(field,dtype=float)-np.mean(field)
    return np.fft.ifft2(abs(np.fft.fft2(centered))**2).real/field.size


def radial_profile(field,block):
    n=field.shape[0]
    assert field.shape==(n,n)
    cov=covariance(field)
    x=np.minimum(np.arange(n),n-np.arange(n))
    radius=np.sqrt(x[:,None]**2+x[None,:]**2)
    bins=np.floor(radius).astype(int)
    count=np.bincount(bins.ravel())
    distance=np.bincount(bins.ravel(),weights=radius.ravel())/count*block
    profile=np.bincount(bins.ravel(),weights=cov.ravel())/count
    keep=distance<=n*block/4
    distance=distance[keep];profile=profile[keep]
    if cov[0,0]<1e-14:return distance,None,0.
    return distance,profile/cov[0,0],float(cov[0,0])


def first_crossing(distance,profile,level=np.exp(-1)):
    if profile is None:return None
    distance=np.asarray(distance);profile=np.asarray(profile)
    below=np.flatnonzero(profile<=level)
    if not len(below):return None
    k=int(below[0])
    if k==0:return float(distance[0])
    f=(profile[k-1]-level)/(profile[k-1]-profile[k])
    return float(distance[k-1]+f*(distance[k]-distance[k-1]))


def boot_matrix(values):
    x=np.asarray(values,float);n=len(x)
    rng=np.random.default_rng(20261124)
    boot=x[rng.integers(n,size=(2000,n))].mean(axis=1)
    return dict(mean=x.mean(axis=0).tolist(),ci95=np.quantile(boot,[.025,.975],axis=0).tolist())


def analyze(root):
    root=Path(root)
    tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    groups=defaultdict(list)
    for t in tasks:
        if t['kind']=='evolve' and t['geometry']=='bulk':
            groups[t['r'],t['refresh'],t['q'],t['L']].append(t)
    rows=[];summary=[];pending=[]
    for key,group in sorted(groups.items()):
        complete=[t for t in group if (root/'done'/f"{t['id']}.json").exists()]
        if len(complete)!=len(group):
            pending.append(dict(r=key[0],refresh=key[1],q=key[2],L=key[3],expected=len(group),completed=len(complete)))
            continue
        current=[]
        for task in group:
            with np.load(root/'out'/task['id']/'states.blk.npz') as maps:
                block=int(maps['block']);times=maps['t']*task['r']
                frames=[]
                for fraction in (.25,.5,.75,1.):
                    k=int(np.argmin(abs(times-task['tau']*fraction)))
                    field=2*maps['ones'][k].astype(float)/block**2-1
                    distance,profile,variance=radial_profile(field,block)
                    crossing=first_crossing(distance,profile)
                    frames.append(dict(fraction=fraction,tau=float(times[k]),
                        global_m=float(field.mean()),coarse_variance=variance,
                        distance=distance.tolist(),normalized_covariance=None if profile is None else profile.tolist(),
                        crossing_1e=crossing,
                        crossing_resolved=crossing is not None and crossing>=block,
                        undefined_reason='uniform coarse field' if profile is None else
                                         ('no crossing before L/4' if crossing is None else None)))
            row=dict(id=task['id'],parent=task['parent_id'],r=task['r'],refresh=task['refresh'],
                     q=task['q'],L=task['L'],block=block,frames=frames)
            rows.append(row);current.append(row)
        record=dict(r=key[0],refresh=key[1],q=key[2],L=key[3],parents=len(current),
                    fractions=[.25,.5,.75,1.],frames=[])
        for k in range(4):
            frames=[row['frames'][k] for row in current]
            valid=all(f['normalized_covariance'] is not None for f in frames)
            crossings=all(f['crossing_1e'] is not None for f in frames)
            record['frames'].append(dict(fraction=frames[0]['fraction'],
                tau=float(np.mean([f['tau'] for f in frames])),distance=frames[0]['distance'],
                all_profiles_defined=valid,all_crossings_defined=crossings,
                all_crossings_resolved=all(f['crossing_resolved'] for f in frames),
                normalized_covariance=boot_matrix([f['normalized_covariance'] for f in frames]) if valid else None,
                crossing_1e=boot_matrix([f['crossing_1e'] for f in frames]) if crossings else None,
                undefined=[dict(id=row['id'],reason=row['frames'][k]['undefined_reason']) for row in current if row['frames'][k]['undefined_reason']]))
        summary.append(record)
    out=root/'analysis';out.mkdir(exist_ok=True)
    report=dict(rows=rows,groups=summary,pending_groups=pending,notes=[
        'Every planned parent must be complete before a parameter group is summarized.',
        'Covariances subtract each snapshot mean, removing the global mode and introducing a finite-box bias.',
        'Maps are spatially averaged over blocks of 32 lattice sites; short-distance correlations are smoothed.',
        'The first radial 1/e crossing is a descriptive domain scale, not a fitted or thermodynamic correlation length.',
        'Crossings below one map block (32 sites) are below spatial resolution and must not be interpreted as physical correlation lengths.',
        'Profiles are truncated at L/4. Uniform fields and missing crossings are undefined, not zero lengths.',
        'Intervals resample independent parents; snapshots and spatial blocks are not independent replicates.',
        'These post-run diagnostics are exploratory; they do not replace the prespecified bulk-reference screen or establish transition order.'])
    atomic_json(out/'bulk_correlations.json',report)
    protocols=defaultdict(list)
    for group in summary:protocols[group['r'],group['refresh'],group['L']].append(group)
    figures=out/'figures';figures.mkdir(exist_ok=True)
    generated=[]
    for (r,refresh,L),group in sorted(protocols.items()):
        fig,axes=plt.subplots(1,2,figsize=(11,4.2));colors=plt.cm.viridis(np.linspace(.1,.9,len(group)))
        for row,color in zip(group,colors):
            last=row['frames'][-1];label=f"q={row['q']:.6g}; n={row['parents']}"
            if last['normalized_covariance']:
                profile=last['normalized_covariance'];x=np.array(last['distance'])
                axes[0].plot(x[1:],profile['mean'][1:],color=color,label=label)
                axes[0].fill_between(x[1:],np.array(profile['ci95'])[0,1:],np.array(profile['ci95'])[1,1:],color=color,alpha=.13)
            else:
                axes[0].plot([],[],color=color,label=label+'; final profile undefined')
            points=[f for f in row['frames'] if f['crossing_1e']]
            if points:
                y=np.array([f['crossing_1e']['mean'] for f in points]);ci=np.array([f['crossing_1e']['ci95'] for f in points])
                axes[1].errorbar([f['tau'] for f in points],y,yerr=np.maximum(0,np.stack([y-ci[:,0],ci[:,1]-y])),color=color,marker='o',ms=3)
        axes[0].axhline(np.exp(-1),color='gray',ls=':',lw=.8)
        axes[0].set(xscale='log',xlabel='Distance (lattice sites)',ylabel='Final normalized radial covariance',ylim=(-.15,1.03))
        axes[1].set(xlabel='Physical time',ylabel='First radial 1/e crossing (sites)',yscale='log')
        if any(f['crossing_1e'] and f['crossing_1e']['mean']<40 for row in group for f in row['frames']):
            axes[1].axhline(32,color='gray',ls=':',lw=.8)
            axes[1].text(.02,.02,'Map resolution: 32 sites',transform=axes[1].transAxes,fontsize=7,color='gray')
        axes[0].legend(fontsize=7);axes[1].ticklabel_format(axis='x',style='sci',scilimits=(0,0))
        for ax in axes:ax.grid(alpha=.2)
        fig.suptitle(f'Coarse bulk correlations: r={r:g}, refresh={refresh:g}, L={L}; parent intervals',fontsize=10)
        fig.tight_layout();name=f'bulk_correlations_r{r:g}_refresh{refresh:g}_L{L}'
        fig.savefig(figures/f'{name}.png',dpi=160);fig.savefig(figures/f'{name}.pdf');plt.close(fig)
        generated.append(name)
    print(json.dumps(dict(complete_groups=len(summary),bulk_trajectories=len(rows),incomplete_groups=len(pending))))
    return generated


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();analyze(a.root)


if __name__=='__main__':main()
