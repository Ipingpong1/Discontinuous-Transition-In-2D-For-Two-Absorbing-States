"""Analyse the timing quench without mistaking early bond drift for ordering."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json

ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
a=ap.parse_args();root=a.root
tasks=[json.loads(x) for x in (root/'manifest.jsonl').read_text().splitlines()]
out=root/'analysis';out.mkdir(parents=True,exist_ok=True)
rows=[]
fig,axes=plt.subplots(1,3,figsize=(13,4))
colors={1:'C0',.9:'C1',.5:'C2',.25:'C3'}
for task in tasks:
    if task['kind']!='evolve' or task.get('role')!='timing_quench' or not (root/'done'/f"{task['id']}.json").exists():continue
    d=root/'out'/task['id'];series=np.loadtxt(d/'series.txt');t=series[:,0]*task['r']
    data=np.load(d/'states.blk.npz');b=int(data['block']);L=int(data['L'])
    m=2*data['ones'].astype(np.float64)/b**2-1
    moments={}
    for size in (128,256,512,1024):
        if size>L or L%size:continue
        scale=size//b;n=L//size
        mb=m.reshape(len(m),n,scale,n,scale).mean(axis=(2,4))
        moments[str(size)]=np.mean(mb**2,axis=(1,2))
    row=dict(id=task['id'],parent=task['parent_id'],r=task['r'],q=task['q'],L=L,
             tau=t.tolist(),rho=series[:,2].tolist(),m=(2*series[:,1]-1).tolist(),
             map_tau=(data['t']*task['r']).tolist(),block_m2={k:v.tolist() for k,v in moments.items()})
    rows.append(row)
    color=colors[task['r']]
    for ax,y in ((axes[0],series[:,2]),(axes[1],(series[:,2]-series[0,2]))):
        ax.plot(t[1:],y[1:],color=color,lw=.8,alpha=.55)
    axes[2].plot(data['t'][1:]*task['r'],moments['512'][1:],color=color,lw=.8,alpha=.55)
for r in sorted({x['r'] for x in rows},reverse=True):
    axes[0].plot([],[],color=colors[r],label=f'r={r:g}')
for ax in axes:
    ax.set_xscale('log');ax.set_xlabel('Physical time');ax.grid(alpha=.2)
axes[0].set_ylabel('Bond activity');axes[0].legend()
axes[1].set_ylabel('Activity change from prepared state');axes[1].axhline(0,color='k',lw=.7)
axes[2].set_ylabel(r'$\langle m_{512}^2\rangle$')
axes[2].set_yscale('log')
if rows:
    baseline=np.mean([x['block_m2']['512'][0] for x in rows])
    axes[2].axhline(baseline,color='gray',ls=':',lw=.8,label='Prepared state')
    axes[2].legend(fontsize=8)
fig.suptitle(f'Timing quench at fixed rule: q=0.04178; {len(rows)}/20 trajectories complete')
fig.tight_layout();fig.savefig(out/'timing_quench.png',dpi=160);fig.savefig(out/'timing_quench.pdf')
plt.close(fig)
atomic_json(out/'timing_quench.json',dict(completed=len(rows),expected=20,rows=rows,
     interpretation='Fixed-rule timing intervention. Block magnetization squared measures ordering even when global magnetization remains near zero. Not a transition-order determination.'))
print('Timing quenches analysed',len(rows),'/ 20')
