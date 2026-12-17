"""Assess finite-lag correlations between blocks without refitting the closure.

The global conditional variance equals the sum of all block covariances,
divided by the squared block count. The independent-block approximation keeps
only its diagonal. Finite-lag correlations can arise through drift coupling
even with independent microscopic noise; this does not test white driving noise.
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
from closure_assessment import bootstrap
from common import atomic_json


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    root=ap.parse_args().root
    source=root/'analysis/interface_responses.json'
    data=json.loads(source.read_text())['spatial_noise']
    identities=0;max_mean_error=0.
    for name in sorted({row['id'] for row in data}):
        with np.load(root/'out'/name/'micro.npz') as sample:
            block_mean=sample['initial_32'][0].mean()+sample['delta_32'][:,0].mean(axis=(1,2))
            global_mean=sample['global_values'][:,:,0].mean(axis=0)
            max_mean_error=max(max_mean_error,float(np.max(abs(block_mean-global_mean))))
            identities+=len(global_mean)
    assert max_mean_error<1e-12, 'Block/global magnetization normalization differs'
    keys=('source_r','q','r','refresh','geometry','nominal_lag')
    grouped=defaultdict(list)
    for row in data:
        assert row['independent_block_variance']>=0 and row['global_variance']>=0
        grouped[tuple(row[k] for k in keys)].append(row)
    summary=[]
    for key,rows in sorted(grouped.items()):
        assert len({r['parent'] for r in rows})==len(rows)
        assert len({r['actual_lag'] for r in rows})==1
        record=dict(zip(keys,key),parents=len(rows),actual_lag=rows[0]['actual_lag'])
        record['cross_block_contribution']=bootstrap([r['cross_block_covariance_sum'] for r in rows])
        ratios=[r['global_variance']/r['independent_block_variance'] for r in rows if r['independent_block_variance']>0]
        record['undefined_ratios']=len(rows)-len(ratios)
        record['variance_ratio']=bootstrap(ratios) if len(ratios)==len(rows) else None
        mean_diagonal=np.mean([r['independent_block_variance'] for r in rows])
        record['ratio_of_parent_means']=float(np.mean([r['global_variance'] for r in rows])/mean_diagonal) if mean_diagonal>0 else None
        summary.append(record)
    # Compare lags on the same independent parents. One-sweep physical duration
    # is protocol-dependent; the paired contrast is within each protocol only.
    by=defaultdict(dict)
    for row in data:
        key=tuple(row[k] for k in ('source_r','q','r','refresh','geometry','parent'))
        assert row['nominal_lag'] not in by[key]
        by[key][row['nominal_lag']]=row
    changes=defaultdict(list)
    for key,lags in by.items():
        if 0 not in lags or 128 not in lags:continue
        a,b=lags[0],lags[128]
        if min(a['independent_block_variance'],b['independent_block_variance'])<=0:continue
        changes[key[:-1]].append(b['global_variance']/b['independent_block_variance']-a['global_variance']/a['independent_block_variance'])
    paired=[dict(zip(('source_r','q','r','refresh','geometry'),key),parents=len(values),
                 lag128_minus_one_sweep_ratio=bootstrap(values)) for key,values in sorted(changes.items())]
    out=root/'analysis'
    atomic_json(out/'spatial_covariance_assessment.json',dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        block=32,groups=summary,paired_lag_changes=paired,
        block_global_mean_check=dict(lags_checked=identities,max_absolute_error=max_mean_error),notes=[
            'Ratios compare conditional global spin variance with the diagonal-only block covariance approximation, on the same initial configuration and physical lag.',
            'Uncertainty resamples independent parents, not clones or spatial blocks. Each parent variance is itself estimated from 16 clones.',
            'The one-step parallel transition has independent site flips; finite-sample intervals need not contain one in every comparison. These exploratory intervals have no multiple-testing adjustment.',
            'Spatial covariance of finite-lag outcomes can arise from drift coupling with white local driving noise. No conclusion about the color or locality of driving noise follows from these ratios alone.',
            'The illustrated q=0.0415, r=0.5-prepared bulk comparison is exploratory and holds the rule parameter fixed, not the distance from each transition.']))
    fig,ax=plt.subplots(figsize=(7,4.5))
    for r,refresh,label in ((1,0,'parallel r=1'),(.5,0,'parallel r=0.5'),(1,1,'full neighbour refresh')):
        chosen=[x for x in summary if x['source_r']==.5 and x['q']==.0415 and x['geometry']=='bulk'
                and x['r']==r and x['refresh']==refresh and x['nominal_lag'] in (8,32,128)]
        assert len(chosen)==3 and all(x['parents']==16 and x['variance_ratio'] is not None for x in chosen)
        chosen.sort(key=lambda x:x['actual_lag'])
        y=np.array([x['variance_ratio']['mean'] for x in chosen]);ci=np.array([x['variance_ratio']['ci95'] for x in chosen])
        ax.errorbar([x['actual_lag'] for x in chosen],y,yerr=np.maximum(0,np.stack([y-ci[:,0],ci[:,1]-y])),
                    marker='o',capsize=3,label=label)
    ax.axhline(1,color='gray',ls=':',lw=1)
    ax.set(xscale='log',xlabel='Physical lag',ylabel='Global variance / independent-block prediction',
           title='Finite-lag spatial covariance; 32 × 32 blocks\nr=0.5 prepared bulk states, q=0.0415; 16 parents')
    ax.legend(fontsize=9);ax.grid(alpha=.2);fig.tight_layout()
    folder=out/'figures';folder.mkdir(exist_ok=True)
    for ext in ('png','pdf'):fig.savefig(folder/f'spatial_covariance_assessment.{ext}',dpi=160)
    plt.close(fig)
    print('SPATIAL_COVARIANCE',len(summary),'groups;',len(paired),'paired lag contrasts')


if __name__=='__main__':main()
