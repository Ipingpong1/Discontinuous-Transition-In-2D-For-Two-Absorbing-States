"""Compare density references on the same accepted front-fit time windows.

The original paired, time-dependent reference remains the primary estimator.
This diagnostic does not choose whichever estimator gives a desired sign.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from analyze import front_widths,front_fitting_mask,interval
from common import atomic_json


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();root=a.root
    tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    tasks=[t for t in tasks if (root/'done'/f"{t['id']}.json").exists()]
    results=json.loads((root/'analysis/results.json').read_text())
    accepted={(x['r'],x['refresh'],x['q'],x['L']) for x in results['macro']['front_screen_groups'] if x['eligible']}
    controls={(t.get('parent'),t['q']):t for t in tasks if t['kind']=='evolve' and t['geometry']=='bulk'}
    rows=[]
    for t in tasks:
        key=(t['r'],t['refresh'],t['q'],t['L'])
        if t['geometry']!='front' or t['kind']!='evolve' or key not in accepted:continue
        control=controls[t['parent'],t['q']]
        cs=np.loadtxt(root/'out'/control['id']/'series.txt');ct=cs[:,0]*t['r']
        tail=ct>=.5*ct[-1];tt=ct[tail];rr=cs[tail,2]
        average=float(np.sum((rr[1:]+rr[:-1])*np.diff(tt)/2)/(tt[-1]-tt[0]))
        with np.load(root/'out'/t['id']/'states.blk.npz') as data:
            L=t['L'];b=int(data['block']);times=data['t']*t['r']
            density=data['bond'].astype(float)/(2*b*b)
        axis=1 if (t['parent_id']//2)%2 else 0
        paired,_,_=front_widths(density,L,axis,times,(ct,cs[:,2]))
        constant,_,_=front_widths(density,L,axis,times,(ct,np.full(len(ct),average)))
        local,_,_=front_widths(density,L,axis,times)
        valid=front_fitting_mask(paired,times,L)
        if valid.sum()<8:continue
        slopes={}
        for label,width in (('paired_time',paired),('paired_constant',constant),('local_far_field',local)):
            slopes[label]=float(np.polyfit(times[valid],width[valid],1)[0]/2) if np.isfinite(width[valid]).all() else None
        rows.append(dict(id=t['id'],parent=t['parent_id'],r=t['r'],refresh=t['refresh'],q=t['q'],L=L,
                         time_window=[float(times[valid].min()),float(times[valid].max())],points=int(valid.sum()),slopes=slopes))
    groups=defaultdict(list)
    for row in rows:groups[(row['r'],row['refresh'],row['q'],row['L'])].append(row)
    summary=[]
    for (r,refresh,q,L),group in sorted(groups.items()):
        record=dict(r=r,refresh=refresh,q=q,L=L,parents=len(group),methods={},paired_differences={})
        for method in ('paired_time','paired_constant','local_far_field'):
            record['methods'][method]=interval([x['slopes'][method] for x in group if x['slopes'][method] is not None])
            if method!='paired_time':
                record['paired_differences'][method]=interval([x['slopes'][method]-x['slopes']['paired_time']
                    for x in group if x['slopes'][method] is not None])
        summary.append(record)
    report=dict(rows=rows,groups=summary,notes=[
        'Only complete parameter groups passing the original front/background screen are included.',
        'All estimators use the same time points selected by the primary paired-reference estimator.',
        'The constant control density averages the second half of the matched unseeded run.',
        'The local-reference comparison is restricted to the original safe band-width window.',
        'Uncertainty resamples parents; a near-zero speed is not by itself a proof of coexistence or transition order.'])
    atomic_json(root/'analysis/front_reference_sensitivity.json',report)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
