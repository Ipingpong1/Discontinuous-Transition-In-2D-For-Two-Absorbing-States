"""Locate errors of the already-frozen closure in fixed geometric regions.

No model is refitted. This is an exploratory diagnosis of a completed holdout
test, using the same geometric masks as the microscopic interface analysis.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from closure_assessment import bootstrap
from common import atomic_json
from interface_response import regions


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();root=a.root
    tasks=[json.loads(line) for line in (root/'manifest.jsonl').read_text().splitlines()]
    rows=[];contributions=[]
    for task in tasks:
        if task['kind']!='micro' or task['role']!='holdout':continue
        if not (root/'done'/f"{task['id']}.json").exists():continue
        with np.load(root/'out'/task['id']/'micro.npz') as data,np.load(root/'out'/task['id']/'prediction.npz') as pred:
            for b in (64,128):
                masks={k:v for k,v in regions(task,b,128).items() if v.any()}
                assert np.all(sum(masks.values())==1),'Regions must partition all blocks'
                for lag in (2,8,32):
                    k=int(np.argmin(abs(data['tau']-lag)));dt=float(data['tau'][k])
                    for response in ('m_one','m_two','a_two'):
                        index=1 if response=='a_two' else 0
                        estimate=pred[f'b{b}_lag{lag}_{response}'].astype(float)
                        actual=data[f'delta_{b}'][k,index].astype(float)/dt
                        error=(estimate-actual)**2
                        floor=data[f'cov_{b}'][k,2 if index else 0].astype(float)/(int(data['clones'])*dt*dt)
                        future=data[f'initial_{b}'][index]+estimate*dt
                        lower=-1 if index==0 else 0
                        overshoot=np.maximum(0,np.maximum(lower-future,future-1))
                        violation=overshoot>1e-6  # Same tolerance as the primary analysis.
                        context=dict(id=task['id'],parent=task['parent_id'],r=task['r'],refresh=task['refresh'],
                                     q=task['q'],geometry=task['geometry'],block=b,lag=lag,actual_lag=dt,response=response)
                        pieces=[]
                        for region,mask in masks.items():
                            part=dict(context,region=region,blocks=int(mask.sum()),block_fraction=float(mask.mean()),
                                      mse=float(error[mask].mean()),sampling_noise_mse=float(floor[mask].mean()),
                                      excess_mse=float((error-floor)[mask].mean()),
                                      bound_violation_fraction=float(violation[mask].mean()),
                                      mean_bound_overshoot=float(overshoot[mask].mean()),
                                      max_bound_overshoot=float(overshoot[mask].max()),
                                      bound_overshoot_above_001_fraction=float((overshoot[mask]>.001).mean()))
                            rows.append(part);pieces.append(part)
                        np.testing.assert_allclose(sum(p['mse']*p['block_fraction'] for p in pieces),error.mean(),atol=1e-18)
                        np.testing.assert_allclose(sum(p['sampling_noise_mse']*p['block_fraction'] for p in pieces),floor.mean(),atol=1e-18)
                        contributions.append(dict(context,total_excess=float((error-floor).mean()),
                            total_violations=float(violation.mean()),
                            boundary_excess=sum(p['block_fraction']*p['excess_mse'] for p in pieces if p['region']=='boundary'),
                            boundary_violations=sum(p['block_fraction']*p['bound_violation_fraction'] for p in pieces if p['region']=='boundary')))
    keys=('r','refresh','block','lag','response','geometry','region')
    groups=defaultdict(lambda:defaultdict(list))
    for row in rows:groups[tuple(row[k] for k in keys)][row['parent']].append(row)
    summary=[]
    for key,parents in sorted(groups.items()):
        record=dict(zip(keys,key))
        for measure in ('mse','sampling_noise_mse','excess_mse','bound_violation_fraction',
                        'mean_bound_overshoot','max_bound_overshoot','bound_overshoot_above_001_fraction'):
            record[measure]=bootstrap([np.mean([x[measure] for x in group]) for group in parents.values()])
        floor=record['sampling_noise_mse']['mean']
        record['mse_over_sampling_floor']=record['mse']['mean']/floor if floor>1e-20 else None
        summary.append(record)
    atomic_json(root/'analysis/closure_regions.json',dict(
        heldout_cases=len({x['id'] for x in rows}),groups=summary,rows=rows,contributions=contributions,
        notes=['Frozen predictions are unchanged; no refitting or selection of new models.',
               'Boundary masks have fixed physical half-width 128; regions partition every block.',
               'All geometric mask contributions reproduce the full-field MSE and sampling floor exactly.',
               'Bound violations use the primary 1e-6 tolerance; overshoot magnitudes distinguish tiny violations from larger excursions.',
               'Confidence intervals resample parents, averaging the two q values within each parent.',
               'This is exploratory localization of heldout errors, not a new confirmatory test.']))
    print('FROZEN_CLOSURE_REGIONS',len({x['id'] for x in rows}),'cases',len(summary),'groups')


if __name__=='__main__':main()
