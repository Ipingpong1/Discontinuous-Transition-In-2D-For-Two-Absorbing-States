"""Inspect a complete front group beside its matched final bulk controls."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--r',type=float,required=True)
    parser.add_argument('--refresh',type=float,required=True)
    parser.add_argument('--q',type=float,required=True)
    parser.add_argument('--L',type=int,required=True)
    a=parser.parse_args();root=a.root
    tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    group=[t for t in tasks if t['kind']=='evolve' and (t['r'],t['refresh'],t['q'],t['L'])==(a.r,a.refresh,a.q,a.L)]
    fronts=sorted([t for t in group if t['geometry']=='front'],key=lambda t:t['parent_id'])
    controls={t['parent']:t for t in group if t['geometry']=='bulk'}
    assert fronts and len({t['parent'] for t in fronts})==len(fronts)
    selected=fronts+[controls[t['parent']] for t in fronts]
    assert all((root/'done'/f"{t['id']}.json").exists() for t in selected),'Wait for every planned front and paired control'
    fig,axes=plt.subplots(len(fronts),4,figsize=(9,2.05*len(fronts)),squeeze=False,layout='constrained')
    records=[]
    for row,task in enumerate(fronts):
        sign=1 if task['parent_id']%2 else -1
        transpose=bool((task['parent_id']//2)%2)
        with np.load(root/'out'/task['id']/'states.blk.npz') as data:
            block=int(data['block']);time=data['t']*task['r'];spin=sign*(2*data['ones'].astype(float)/block**2-1)
        indices=[0,int(np.argmin(abs(time-.5*time[-1]))),len(time)-1]
        frames=[spin[k] for k in indices]
        control=controls[task['parent']]
        with np.load(root/'out'/control['id']/'states.blk.npz') as data:
            b=int(data['block']);frames.append(sign*(2*data['ones'][-1].astype(float)/b**2-1))
            control_time=float(data['t'][-1]*task['r'])
        for column,frame in enumerate(frames):
            ax=axes[row,column]
            im=ax.imshow(frame.T if transpose else frame,cmap='RdBu_r',vmin=-1,vmax=1,origin='lower',interpolation='nearest',extent=(0,a.L,0,a.L))
            ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(f'Front: τ={time[indices[column]]:g}' if column<3 else f'Unseeded bulk: τ={control_time:g}',fontsize=8)
        axes[row,0].set_ylabel(f"Parent {task['parent_id']}",fontsize=9)
        records.append(dict(front=task['id'],control=control['id'],seed_sign=sign,transposed_for_display=transpose,front_times=[float(time[k]) for k in indices],bulk_time=control_time))
    fig.colorbar(im,ax=axes.ravel().tolist(),shrink=.65,label='Block magnetization aligned with seeded absorbing spin')
    fig.suptitle(f'Front morphology: r={a.r:g}, refresh={a.refresh:g}, q={a.q:g}, L={a.L}\nRed = seeded absorbing spin; blue = opposite spin; fixed color scale',fontsize=11)
    out=root/'analysis/figures';out.mkdir(parents=True,exist_ok=True)
    stem=f'front_morphology_r{a.r:g}_refresh{a.refresh:g}_q{a.q:.7f}_L{a.L}'
    for ext in ('png','pdf'):fig.savefig(out/f'{stem}.{ext}',dpi=160)
    plt.close(fig)
    atomic_json(out/f'{stem}.json',dict(rows=records,notes=['Spin signs align to the seeded absorbing state. Vertical initial bands are transposed for display only.','Maps use a common [-1,1] color scale. Complete groups include fronts without usable late-time slopes.','These maps diagnose morphology; they do not by themselves determine coexistence or transition order.']))
    print(out/f'{stem}.png')


if __name__=='__main__':main()
