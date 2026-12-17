"""Paired timing contrasts from identical prepared configurations; no refitting."""
import argparse
from collections import defaultdict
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
    a=ap.parse_args();root=a.root
    source=json.loads((root/'analysis/interface_responses.json').read_text())['rows']
    keys=('parent','q','geometry','region','width','nominal_lag')
    full={tuple(x[k] for k in keys):x for x in source if x['r']==1 and x['refresh']==0}
    pairs=[]
    for row in source:
        if row['refresh']!=0 or row['r']==1:continue
        original=full.get(tuple(row[k] for k in keys))
        if original is None:continue
        record={k:row[k] for k in keys}
        record.update(source_r=row['source_r'],comparison_r=row['r'],block=row['block'],
                      full_lag=original['actual_lag'],comparison_lag=row['actual_lag'],
                      matched_physical_lags=bool(np.isclose(original['actual_lag'],row['actual_lag'])))
        for field in ('activity_drift','aligned_m_drift','mean_block_m_variance'):
            record[field+'_difference']=original[field]-row[field] if original[field] is not None else None
        record['block_variance_ratio']=original['mean_block_m_variance']/row['mean_block_m_variance'] if row['mean_block_m_variance']>0 else None
        pairs.append(record)
    group_keys=('source_r','q','comparison_r','geometry','region','width','nominal_lag')
    groups=defaultdict(list)
    for row in pairs:groups[tuple(row[k] for k in group_keys)].append(row)
    summary=[]
    measures=('activity_drift_difference','aligned_m_drift_difference','mean_block_m_variance_difference','block_variance_ratio')
    for key,rows in sorted(groups.items()):
        assert len({row['parent'] for row in rows})==len(rows)
        record=dict(zip(group_keys,key),parents=len(rows),matched_physical_lags=all(row['matched_physical_lags'] for row in rows),
                    full_lag=rows[0]['full_lag'],comparison_lag=rows[0]['comparison_lag'])
        for measure in measures:
            values=[row[measure] for row in rows if row[measure] is not None]
            record[measure]=bootstrap(values) if values else None
        summary.append(record)
    atomic_json(root/'analysis/paired_timing_response.json',dict(pairs=pairs,groups=summary,notes=[
        'All differences are r=1 minus the comparison r, on identical initial configurations at fixed q.',
        'Uncertainty resamples independent parents, not clones or spatial blocks.',
        'One-sweep durations differ across r; later nominal lags may also differ through integer quantization. Matched-physical-lag status is explicit.',
        'Aligned magnetization drift points toward the seeded absorbing spin. It is a regional spin-polarization rate, not a front velocity.',
        'Block-variance ratios describe conditional finite-lag fluctuations, not macroscopic white-noise amplitudes.',
        'The highlighted comparison was selected after inspecting outcomes and is exploratory. Fixed q does not mean equal distance from each protocol transition.']))
    chosen=[row for row in summary if row['source_r']==.5 and row['q']==.0415 and row['comparison_r']==.5
            and row['geometry']=='front' and row['region']=='boundary' and row['width']==128
            and row['nominal_lag'] in (8,32,128)]
    assert len(chosen)==3 and all(row['parents']==16 and row['matched_physical_lags'] for row in chosen)
    chosen.sort(key=lambda row:row['full_lag']);x=[row['full_lag'] for row in chosen]
    fig,axes=plt.subplots(1,3,figsize=(12,3.8))
    labels=[('activity_drift_difference','Activity-drift difference',0),
            ('aligned_m_drift_difference','Absorbing-spin polarization-drift difference',0),
            ('block_variance_ratio','Conditional block-variance ratio',1)]
    for ax,(measure,label,baseline) in zip(axes,labels):
        y=np.array([row[measure]['mean'] for row in chosen]);ci=np.array([row[measure]['ci95'] for row in chosen])
        ax.errorbar(x,y,yerr=np.maximum(0,np.stack([y-ci[:,0],ci[:,1]-y])),marker='o',capsize=3)
        ax.axhline(baseline,color='gray',ls=':',lw=.8);ax.set(xscale='log',xlabel='Physical lag',ylabel=label)
        ax.grid(alpha=.2)
    fig.suptitle('Paired r=1 versus r=0.5 at fixed q=0.0415; front boundary, 16 parents',fontsize=10)
    fig.tight_layout();out=root/'analysis/figures';out.mkdir(exist_ok=True)
    fig.savefig(out/'paired_timing_front_response.png',dpi=160);fig.savefig(out/'paired_timing_front_response.pdf');plt.close(fig)
    print('PAIRED_TIMING_RESPONSE',len(pairs),'parent contrasts',len(summary),'groups')


if __name__=='__main__':main()
