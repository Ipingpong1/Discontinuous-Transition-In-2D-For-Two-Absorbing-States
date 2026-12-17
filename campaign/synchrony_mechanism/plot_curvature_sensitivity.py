"""Visualize the completed, prespecified estimator and flat-front comparisons."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    args = ap.parse_args()
    folder = args.root/'analysis'
    files = [folder/name for name in ('results.json', 'curvature_sensitivity.json',
                                      'front_reference_sensitivity.json')]
    primary, sensitivity, fronts = [json.loads(p.read_text()) for p in files]
    assert primary['completed'] == primary['total'] and primary['failed'] == 0
    assert len(sensitivity['groups']) == 1, 'This figure expects one controlled parameter group'
    group = sensitivity['groups'][0]
    assert group['completion']['complete']
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), gridspec_kw={'width_ratios':[1, 1.3]})
    ax = axes[0]
    radii = group['radius_groups']
    for color, rg in zip(plt.cm.viridis(np.linspace(.1, .85, len(radii))), radii):
        rows = [x for x in group['trajectory_predictors'] if x['R0'] == rg['R0']]
        ax.scatter([x['effective_radius'] for x in rows], [x['area_slope'] for x in rows],
                   color=color, s=25, alpha=.8,
                   label=f"R₀={rg['R0']}: {rg['usable']}/{rg['planned']} usable")
    if group['trajectory_predictors']:
        x = np.array([p['effective_radius'] for p in group['trajectory_predictors']])
        xx = np.linspace(x.min(), x.max(), 100)
        for name, style, label in [('integral_radius', '-', 'All usable trajectories'),
                                   ('integral_complete_radius_groups', '--', 'Complete radius groups')]:
            fit = group['variants'][name]
            if fit['eligible']:
                lo, hi = np.array(fit['ci95'])[:,1]
                ax.plot(xx, fit['a']*xx-fit['K'], style, color='.2', lw=1.3,
                        label=f"{label}\nK={fit['K']:.3g} [{lo:.3g}, {hi:.3g}]")
    ax.axhline(0, color='.7', lw=.7)
    ax.set(xlabel='Effective radius from time integral (sites)',
           ylabel='Slope of R²/2 (sites² / physical time)', title='Conditional area-growth law')
    legend_handles, legend_labels = ax.get_legend_handles_labels()
    ax.grid(alpha=.15)
    labels, estimates = [], []
    for name, label in [('primary_mean_radius', 'Curvature: mean radius (primary)'),
                         ('integral_radius', 'Curvature: integral radius'),
                         ('integral_complete_radius_groups', 'Curvature: complete radius groups')]:
        fit = group['variants'][name]
        if fit['eligible']:
            labels.append(label)
            estimates.append((fit['a'], np.array(fit['ci95'])[:,0], '#346b99'))
    for front in fronts['groups']:
        if all(front[k] == group[k] for k in ('r','refresh','q','L')):
            for name, label in [('paired_time', 'Flat front: paired time reference'),
                                ('paired_constant', 'Flat front: constant reference'),
                                ('local_far_field', 'Flat front: local reference')]:
                item = front['methods'][name]
                labels.append(label)
                estimates.append((item['mean'], np.array(item['ci95']), '#ad6034'))
    ax = axes[1]
    for i, (mean, ci, color) in enumerate(estimates):
        ax.plot(ci*1e4, [i,i], color=color, lw=1.8)
        ax.plot(mean*1e4, i, 'o', color=color, ms=5)
    ax.axvline(0, color='.6', lw=.8)
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    ax.invert_yaxis()
    ax.set(xlabel='Large-radius intercept a or flat-front velocity (×10⁻⁴)',
           title='Curvature intercept versus flat-front speed')
    ax.grid(axis='x', alpha=.15)
    fig.suptitle(f"r={group['r']:g}, q={group['q']:g}, L={group['L']}; parent-bootstrap intervals", fontsize=11)
    fig.legend(legend_handles, legend_labels, loc='lower center',
               bbox_to_anchor=(.5,.07), ncol=3, fontsize=8)
    fig.text(.5, .01, 'Finite-window radius proxies; all seed fates retained. '
             'Paired estimator/front contrasts are reported separately; K is not a surface-tension measurement.\n'
             'Largest seeds show small clipping by the area disk; see the separate geometry audit.',
             ha='center', fontsize=8)
    fig.tight_layout(rect=(0,.27,1,.94))
    out = folder/'figures'
    out.mkdir(exist_ok=True)
    for ext in ('png','pdf'):
        fig.savefig(out/f'curvature_sensitivity.{ext}', dpi=180)
    plt.close(fig)
    atomic_json(out/'curvature_sensitivity.json', dict(
        sources_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files+[Path(__file__)]},
        notes=['No estimator is selected according to its agreement with the flat front.',
               'All eligible prespecified estimates are displayed. Missing late slopes remain in the seed-fate denominator.']))
    print(out/'curvature_sensitivity.png')


if __name__ == '__main__':
    main()
