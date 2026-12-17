"""Assess frozen drift/noise predictions against finite-clone uncertainty.

Mean-drift targets estimated from n clones have sampling MSE Var(delta)/(n*tau^2).
Subtracting this floor is unbiased; negative residual estimates remain visible.
For variance targets, trigamma((n-1)/2) is a Gaussian log-variance noise benchmark,
not a theorem for non-Gaussian or rare-event clone increments.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from scipy.special import digamma,polygamma
from common import atomic_json


def bootstrap(values):
    x=np.asarray(values,float);n=len(x)
    if n<2:return dict(mean=float(x.mean()),ci95=None,parents=n)
    rng=np.random.default_rng(20261124)
    means=x[rng.integers(n,size=(2000,n))].mean(axis=1)
    return dict(mean=float(x.mean()),ci95=np.quantile(means,[.025,.975]).tolist(),parents=n)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();root=a.root
    results=json.loads((root/'analysis/results.json').read_text())
    rows=results['micro']['prediction_rows']
    groups=defaultdict(lambda:defaultdict(list))
    keys=('r','refresh','block','lag','response')
    for row in rows:groups[tuple(row[k] for k in keys)][row['parent']].append(row)
    summary=[]
    for key,parents in sorted(groups.items()):
        response=key[-1];out=dict(zip(keys,key))
        if response.startswith('var'):
            entries=[v for v in parents.values() if all('log_mse' in x for x in v)]
            if not entries:continue
            out['log_mse']=bootstrap([np.mean([x['log_mse'] for x in v]) for v in entries])
            out['log_bias']=bootstrap([np.mean([x['log_bias'] for x in v]) for v in entries])
            n=entries[0][0]['clones'];nu=n-1
            out['gaussian_log_sampling_variance']=float(polygamma(1,nu/2))
            out['gaussian_log_sample_variance_bias']=float(digamma(nu/2)-np.log(nu/2))
            out['target']='The frozen model was trained on log(sample variance), not an analytically bias-corrected population variance.'
        else:
            for measure in ('mse','zero_mse','sampling_noise_mse','excess_mse','bias','bound_violation_fraction'):
                out[measure]=bootstrap([np.mean([x[measure] for x in v]) for v in parents.values()])
            floor=out['sampling_noise_mse']['mean']
            out['mse_over_sampling_floor']=out['mse']['mean']/floor if floor>0 else None
            out['zero_mse_over_sampling_floor']=out['zero_mse']['mean']/floor if floor>0 else None
        summary.append(out)
    # Fair one-field/two-field comparison uses the same noisy target and parent.
    by={tuple(x[k] for k in ('id','block','lag','response')):x for x in rows}
    differences=defaultdict(lambda:defaultdict(list))
    for row in rows:
        if row['response']!='m_two':continue
        other=by[row['id'],row['block'],row['lag'],'m_one']
        differences[row['r'],row['refresh'],row['block'],row['lag']][row['parent']].append(row['mse']-other['mse'])
    comparison=[]
    for key,parents in sorted(differences.items()):
        comparison.append(dict(zip(keys[:-1],key),two_minus_one_mse=bootstrap([np.mean(v) for v in parents.values()])))
    atomic_json(root/'analysis/closure_assessment.json',dict(heldout_cases=len({x['id'] for x in rows}),groups=summary,
       paired_models=comparison,notes=['Negative excess-MSE estimates are retained rather than clipped.',
       'Confidence intervals resample parents; clone descendants and blocks are not independent parents.',
       'A model at the sampling floor is useful only if the zero-drift baseline is measurably worse.',
       'A Gaussian log-variance sampling benchmark does not test temporal whiteness or spatial independence.',
       'The one-field and two-field polynomial bases are not nested; improved prediction alone does not establish that activity is an indispensable state variable.',
       'Short-lag closure success alone does not validate a macroscopic stochastic PDE or determine transition order.']))
    print('CLOSURE_ASSESSMENT',len({x['id'] for x in rows}),'heldout cases',len(summary),'groups')


if __name__=='__main__':main()
