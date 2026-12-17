"""Inspect every completed droplet parent using spin and activity maps.

Figures retain failed/extinct seeds and use fixed physical color scales. They
are morphology diagnostics, not a replacement for controls or radius fits.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json


def active_core(density,spin,L,reference):
    """Locate the activity-weighted periodic centroid and inspect its inner core."""
    total=float(density.sum());n=density.shape[0];block=L/n
    if total<=0:return dict(defined=False,reason='no activity')
    if reference<=.005:return dict(defined=False,reason='bulk reference unresolved')
    coords=(np.arange(n)+.5)*block;yy,xx=np.meshgrid(coords,coords,indexing='ij')
    zx=np.sum(density*np.exp(2j*np.pi*xx/L))/total;zy=np.sum(density*np.exp(2j*np.pi*yy/L))/total
    radius=float(L*np.sqrt(density.mean()/reference/np.pi))
    if min(abs(zx),abs(zy))<.2 or radius>=.45*L:
        return dict(defined=False,reason='activity not localized enough for a unique core',equimolar_radius=radius)
    cx=float(np.angle(zx)*L/(2*np.pi)%L);cy=float(np.angle(zy)*L/(2*np.pi)%L)
    dx=(xx-cx+L/2)%L-L/2;dy=(yy-cy+L/2)%L-L/2
    core=dx*dx+dy*dy<(.4*radius)**2
    if core.sum()<8:return dict(defined=False,reason='core below map resolution',equimolar_radius=radius)
    return dict(defined=True,equimolar_radius=radius,centroid=[cx,cy],centroid_resultant=[float(abs(zx)),float(abs(zy))],
                core_radius=.4*radius,core_blocks=int(core.sum()),core_aligned_spin=float(spin[core].mean()),
                core_activity=float(density[core].mean()),control_activity=float(reference),
                core_activity_ratio=float(density[core].mean()/reference))


def analyze(root):
    root=Path(root);out=root/'analysis';folder=out/'figures';folder.mkdir(exist_ok=True)
    tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    controls={(t.get('parent'),t['q']):t for t in tasks if t['kind']=='evolve' and t['geometry']=='bulk'}
    groups=defaultdict(list)
    for task in tasks:
        if task['kind']=='evolve' and task['geometry'] in ('drop','active_drop'):
            groups[task['r'],task['refresh'],task['q'],task['L'],task['geometry'],task['R']].append(task)
    rows=json.loads((out/'results.json').read_text())['macro']['runs']
    measured={row['id']:row for row in rows}
    old=json.loads((out/'droplet_montages.json').read_text()) if (out/'droplet_montages.json').exists() else {}
    old={g['name']:g for g in old.get('groups',[])}
    records=[];pending=[];generated=[]
    for (r,refresh,q,L,geometry,R),group in sorted(groups.items()):
        completed=[t for t in group if t['id'] in measured and (root/'done'/f"{t['id']}.json").exists()]
        if len(completed)!=len(group):
            pending.append(dict(r=r,refresh=refresh,q=q,L=L,geometry=geometry,R=R,expected=len(group),completed=len(completed)))
            continue
        group.sort(key=lambda t:t['parent_id'])
        name=f'morphology_{geometry}_r{r:g}_refresh{refresh:g}_q{q:.7f}_L{L}_R{R}'
        passing=sum(measured[t['id']]['reference_screen']['eligible'] for t in group)
        signature=[]
        for t in group:
            stat=(root/'out'/t['id']/'states.blk.npz').stat()
            signature.append([t['id'],stat.st_size,stat.st_mtime_ns,measured[t['id']]['reference_screen']])
        fingerprint=hashlib.sha256(json.dumps(['layout_v3_core',signature],sort_keys=True).encode()).hexdigest()
        record=dict(name=name,signature=fingerprint,r=r,refresh=refresh,q=q,L=L,geometry=geometry,R=R,
                    parents=len(group),control_screens_passing=passing,ids=[t['id'] for t in group])
        records.append(record);generated.append(name)
        if old.get(name,{}).get('signature')==fingerprint and all((folder/f'{name}.{ext}').exists() for ext in ('png','pdf')):
            record['core_diagnostics']=old[name]['core_diagnostics'];continue
        record['core_diagnostics']=[]
        fractions=(0.,.5,1.)
        fig,axes=plt.subplots(len(group),6,figsize=(13.5,2.1*len(group)),squeeze=False)
        for row,task in enumerate(group):
            control=controls.get((task['parent'],task['q']))
            control_path=root/'out'/control['id']/'series.txt' if control else None
            cs=np.loadtxt(control_path) if control_path is not None and control_path.exists() and (root/'done'/f"{control['id']}.json").exists() else None
            with np.load(root/'out'/task['id']/'states.blk.npz') as data:
                block=int(data['block']);times=data['t']*r;sign=2*(task['parent_id']%2)-1
                for col,fraction in enumerate(fractions):
                    k=int(np.argmin(abs(times-task['tau']*fraction)))
                    spin=sign*(2*data['ones'][k].astype(float)/block**2-1)
                    activity=data['bond'][k].astype(float)/(2*block**2)
                    if geometry=='active_drop' and cs is not None:
                        ref=float(np.interp(times[k],cs[:,0]*r,cs[:,2]))
                        record['core_diagnostics'].append(dict(id=task['id'],parent=task['parent_id'],tau=float(times[k]),
                                                               **active_core(activity,spin,L,ref)))
                    elif geometry=='active_drop':
                        record['core_diagnostics'].append(dict(id=task['id'],parent=task['parent_id'],tau=float(times[k]),
                                                               defined=False,reason='matched control not complete'))
                    for offset,field,cmap,low,high in ((0,spin,'coolwarm',-1,1),(1,activity,'magma',0,.30)):
                        ax=axes[row,2*col+offset]
                        artist=ax.imshow(field,origin='lower',extent=(0,L,0,L),vmin=low,vmax=high,cmap=cmap,interpolation='nearest')
                        if offset==0:spin_artist=artist
                        else:activity_artist=artist
                        ax.set(xticks=[],yticks=[])
                        if row==0:ax.set_title(('Aligned spin' if offset==0 else 'Bond activity')+f'\nτ={times[k]:.3g}',fontsize=8)
                        if col==0 and offset==0:ax.set_ylabel(f"Parent {task['parent_id']}",fontsize=9)
        fig.suptitle(f'{geometry}: r={r:g}, refresh={refresh:g}, q={q:.7f}, L={L}, R₀={R}\n'
                     f'All {len(group)} parents shown; matched-control screens passing: {passing}/{len(group)}',fontsize=10)
        fig.subplots_adjust(left=.04,right=.98,bottom=.10,top=.88,wspace=.06,hspace=.08)
        bar1=fig.add_axes([.08,.035,.36,.015]);bar2=fig.add_axes([.56,.035,.36,.015])
        fig.colorbar(spin_artist,cax=bar1,orientation='horizontal',label='Spin aligned with the seeded absorbing state')
        fig.colorbar(activity_artist,cax=bar2,orientation='horizontal',label='Bond activity (fixed scale)')
        fig.savefig(folder/f'{name}.png',dpi=180,bbox_inches='tight');fig.savefig(folder/f'{name}.pdf',bbox_inches='tight');plt.close(fig)
    atomic_json(out/'droplet_montages.json',dict(groups=records,pending_groups=pending,notes=[
        'Every planned parent is included once its radius/parameter group is complete; extinct seeds are never omitted.',
        'Spin is multiplied by the seeded absorbing-spin sign, so red always denotes that state.',
        'Bond activity uses the same fixed 0 to 0.30 color scale; it is not normalized to a potentially decaying background.',
        'Active-seed core diagnostics use the activity-weighted periodic centroid and a radius 0.4 times the whole-lattice equimolar radius; diffuse, extinct and unresolved cores remain undefined.',
        'Core diagnostics were chosen after inspecting the maps and are exploratory checks for volume activity, not independent transition-order tests.',
        'Control-screen counts are descriptive QC, not proofs of stationarity. Images do not establish nucleation or compact-interface dynamics.']))
    print('DROPLET_MORPHOLOGY',len(records),'complete groups;',len(pending),'pending groups')
    return generated


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    analyze(ap.parse_args().root)
