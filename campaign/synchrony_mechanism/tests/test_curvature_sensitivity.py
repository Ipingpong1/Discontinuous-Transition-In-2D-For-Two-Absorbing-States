"""Deterministic radial laws test finite-window bias and completion guards."""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from curvature_sensitivity import radius_predictors, fit, assess

t = np.array([0., 1., 2., 4., 10.])
a = .3
p = radius_predictors(t, 100 + a*t)
assert abs(p['area_slope'] - a*p['effective_radius']) < 1e-10
assert abs(p['area_slope'] - a*p['mean_radius']) > .05

a, K = .0001, .15
def simulated(n):
    rows = []
    t = np.linspace(0, 4e6, n)
    for R in (1024, 1536, 2048):
        radius = solve_ivp(lambda t,y: a-K/y, (0,4e6), [R], t_eval=t,
                           rtol=1e-11, atol=1e-9).y[0]
        for parent in range(8):
            rows.append(dict(parent=parent, R0=R, **radius_predictors(t, radius)))
    return fit(rows, 'effective_radius')
coarse, fine = simulated(81), simulated(801)
truth = np.array([a,K])
assert np.all(np.abs(fine-truth) < np.abs(coarse-truth)/50)
assert np.allclose(fine, truth, rtol=2e-7)
t = np.linspace(0,1e6,81)
p = radius_predictors(t, np.sqrt(1024**2-2*K*t))
assert abs(p['area_slope']+K) < 1e-12

# Enough usable curves and controls can still belong to an unfinished group.
planned, rows, curves = [], [], []
for parent in range(8):
    rows.append(dict(id=f'bulk{parent}', kind='evolve', geometry='bulk', parent=parent, r=.75,
                     refresh=0.,q=.04,L=8192,reference_screen=dict(eligible=True)))
    for R in (1024,1536,2048,2300):
        task=dict(id=f'drop{parent}_{R}', kind='evolve',geometry='drop', parent_id=parent,
                  R=R,r=.75,refresh=0.,q=.04,L=8192)
        planned.append(task)
        if R==2300:
            continue
        t=np.linspace(0,100,21); radius=R+.01*t; mask=t>=15
        p=radius_predictors(t[mask],radius[mask])
        rows.append(dict(task,parent=parent,R0=R,radius_window=2700,R_mean=p['mean_radius'],
                         area_speed_2pi=p['area_slope']))
        curves.append(dict(id=task['id'],tau=t.tolist(),value=radius.tolist()))
report=assess(dict(macro=dict(runs=rows,curves=curves)),planned,110)['groups'][0]
assert report['variants']['integral_radius']['fit_available']
assert all(not v['eligible'] for v in report['variants'].values())
assert not report['completion']['complete']
assert not report['flat_front_comparison_ready']
assert report['radius_groups'][-1]['usable']==0
print('CURVATURE_SENSITIVITY_CHECKS_PASSED')
