"""Prespecified finite-window sensitivity; never changes the primary growth fit."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from analyze import droplet_fitting_mask, droplet_group_completion, growth_background_screen
from common import atomic_json


def slope(t, y):
    t = np.asarray(t, float)
    t = t - t.mean()
    return float(t @ np.asarray(y, float) / (t @ t))


def radius_predictors(t, radius):
    t, radius = np.asarray(t, float), np.asarray(radius, float)
    if len(t) < 2 or np.any(np.diff(t) <= 0) or not np.isfinite(radius).all():
        raise ValueError('Need finite radii at strictly increasing times')
    integral = np.r_[0., np.cumsum(np.diff(t) * (radius[1:] + radius[:-1]) / 2)]
    return dict(mean_radius=float(radius.mean()), effective_radius=slope(t, integral),
                area_slope=slope(t, radius ** 2 / 2))


def fit(rows, predictor):
    if len(rows) < 8 or len({x['R0'] for x in rows}) < 3:
        return None
    X = np.array([[x[predictor], -1] for x in rows])
    if np.linalg.matrix_rank(X) < 2:
        return None
    return np.linalg.lstsq(X, [x['area_slope'] for x in rows], rcond=None)[0]


def assess(result, planned, xi):
    macro = result['macro']
    curves = {x['id']: x for x in macro['curves']}
    groups = sorted({(t['r'], t['refresh'], t['q'], t['L']) for t in planned
                     if t.get('geometry') == 'drop'})
    reports = []
    for r, refresh, q, L in groups:
        key = (r, refresh, q, L)
        match = lambda x: (x['r'], x['refresh'], x['q'], x['L']) == key
        tasks = [t for t in planned if t.get('geometry') == 'drop' and match(t)]
        parents = sorted({t['parent_id'] for t in tasks})
        rows = []
        for row in macro['runs']:
            if row['geometry'] != 'drop' or not match(row):
                continue
            c = curves[row['id']]
            t = np.asarray(c['tau'], float)
            radii = np.array([np.nan if v is None else v for v in c['value']])
            mask = droplet_fitting_mask(radii, t, xi, row['radius_window'])
            assert (mask.sum() >= 8) == ('area_speed_2pi' in row), row['id']
            if mask.sum() < 8:
                continue
            p = radius_predictors(t[mask], radii[mask])
            assert np.isclose(p['mean_radius'], row['R_mean'], rtol=1e-10)
            assert np.isclose(p['area_slope'], row['area_speed_2pi'], rtol=1e-9, atol=1e-11)
            rows.append(dict(id=row['id'], parent=row['parent'], R0=row['R0'],
                             n_points=int(mask.sum()), time_window=t[mask][[0,-1]].tolist(), **p))
        radius_groups = []
        for R in sorted({t['R'] for t in tasks}):
            expected = {t['id'] for t in tasks if t['R'] == R}
            usable = {x['id'] for x in rows if x['R0'] == R}
            radius_groups.append(dict(R0=R, planned=len(expected), usable=len(usable),
                                      all_parents_usable=expected == usable))
        complete_radii = {x['R0'] for x in radius_groups if x['all_parents_usable']}
        background = growth_background_screen(macro['runs'], set(parents), r, refresh, q, L)
        completion = droplet_group_completion(macro['runs'], planned, r, refresh, q, L)
        planned_fronts = {t['id'] for t in planned if t.get('geometry') == 'front' and match(t)}
        fronts = {x['parent']: x['front_speed'] for x in macro['runs']
                  if x['geometry'] == 'front' and match(x) and x.get('front_speed_eligible')}
        observed_fronts = {x['id'] for x in macro['runs'] if x['geometry'] == 'front'
                           and match(x) and x.get('front_speed_eligible')}
        fronts_ready = bool(planned_fronts and planned_fronts == observed_fronts and set(fronts) == set(parents))
        variants = [('primary_mean_radius', rows, 'mean_radius'),
                    ('integral_radius', rows, 'effective_radius'),
                    ('integral_complete_radius_groups', [x for x in rows if x['R0'] in complete_radii], 'effective_radius')]
        draws = np.random.default_rng(1234).choice(parents, (500, len(parents)), replace=True)
        fitted, boots = {}, {}
        for name, selected, predictor in variants:
            coef = fit(selected, predictor)
            info = dict(n=len(selected), radii=sorted({x['R0'] for x in selected}),
                        fit_available=coef is not None, eligible=False)
            if coef is not None:
                boot = np.full((500, 2), np.nan)
                for i, draw in enumerate(draws):
                    b = fit([x for p in draw for x in selected if x['parent'] == p], predictor)
                    if b is not None:
                        boot[i] = b
                boots[name] = boot
                info.update(a=float(coef[0]), K=float(coef[1]),
                            ci95=np.nanquantile(boot, [.025, .975], axis=0).tolist(),
                            valid_bootstraps=int(np.isfinite(boot).all(axis=1).sum()),
                            eligible=bool(completion['complete'] and background['eligible']))
                if fronts_ready:
                    vf = float(np.mean(list(fronts.values())))
                    fb = np.array([np.mean([fronts[p] for p in draw]) for draw in draws])
                    info['a_minus_flat_front'] = dict(mean=float(coef[0]-vf),
                        ci95=np.nanquantile(boot[:,0]-fb, [.025,.975]).tolist(), flat_front_mean=vf)
            fitted[name] = info
        contrasts = {}
        if 'primary_mean_radius' in boots:
            base = fitted['primary_mean_radius']
            for name in boots:
                if name == 'primary_mean_radius':
                    continue
                contrasts[name+'_minus_primary'] = dict(
                    mean=[fitted[name][k]-base[k] for k in ('a','K')],
                    ci95=np.nanquantile(boots[name]-boots['primary_mean_radius'], [.025,.975], axis=0).tolist())
        reports.append(dict(r=r, refresh=refresh, q=q, L=L, xi=xi,
            background_screen=background, completion=completion, radius_groups=radius_groups,
            flat_front_comparison_ready=fronts_ready, variants=fitted, paired_contrasts=contrasts,
            trajectory_predictors=rows))
    return dict(groups=reports, warning='Prespecified estimator sensitivity only. All seed fates remain in the primary report. Conditional stochastic radius and preparation effects remain; this is not a surface-tension measurement.')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--xi', type=float, required=True)
    a = ap.parse_args()
    source = a.root/'analysis/results.json'
    manifest = a.root/'manifest.jsonl'
    result = assess(json.loads(source.read_text()), [json.loads(x) for x in manifest.read_text().splitlines()], a.xi)
    result['sources_sha256'] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (source, manifest, Path(__file__))}
    atomic_json(a.root/'analysis/curvature_sensitivity.json', result)
    print(json.dumps([{k:g[k] for k in ('r','q','L','radius_groups','variants')} for g in result['groups']], indent=2))


if __name__ == '__main__':
    main()
