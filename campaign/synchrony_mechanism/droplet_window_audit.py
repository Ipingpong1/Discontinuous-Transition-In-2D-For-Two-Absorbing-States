"""Post-run geometry diagnostic; does not revise any radius or growth estimator."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from analyze import droplet_fitting_mask
from common import atomic_json


def component_geometry(field, block, window, far_radius, threshold):
    labels, n = ndimage.label(field >= threshold, structure=np.ones((3,3)))
    if not n:
        return None
    counts = np.bincount(labels.ravel())[1:]
    label = int(np.argmax(counts)) + 1
    core = labels == label
    size = int(core.sum())
    L = field.shape[0]*block
    xy = (np.arange(field.shape[0])+.5)*block-L/2
    distance = np.hypot(xy[:,None], xy[None,:])
    y, x = np.nonzero(core)
    return dict(component_blocks=size, component_area=size*block**2,
        outside_window_fraction=float(np.count_nonzero(core & (distance >= window))/size),
        in_far_reference_fraction=float(np.count_nonzero(core & (distance > far_radius))/size),
        max_block_center_radius=float(distance[core].max()),
        centroid_distance=float(np.hypot(xy[x].mean(), xy[y].mean())),
        contains_center_block=bool(core[field.shape[0]//2, field.shape[1]//2]),
        touches_box_edge=bool(core[0].any() or core[-1].any() or core[:,0].any() or core[:,-1].any()),
        largest_to_second_area_ratio=float(size/np.sort(counts)[-2]) if n > 1 else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--radius', type=int, required=True)
    ap.add_argument('--xi', type=float, required=True)
    args = ap.parse_args()
    root = args.root
    tasks = [json.loads(s) for s in (root/'manifest.jsonl').read_text().splitlines()]
    tasks = [t for t in tasks if t.get('geometry') == 'drop' and t.get('R') == args.radius]
    assert tasks and all((root/'done'/f"{t['id']}.json").exists() for t in tasks)
    primary = json.loads((root/'analysis/results.json').read_text())['macro']
    rows = {x['id']:x for x in primary['runs']}
    curves = {x['id']:x for x in primary['curves']}
    reports, final_fields, sources = [], [], []
    for task in sorted(tasks, key=lambda t:t['parent_id']):
        source = root/'out'/task['id']/'states.blk.npz'
        sources.append(source)
        with np.load(source) as data:
            block = int(data['block'])
            times = data['t']*task['r']
            sign = 1 if task['parent_id']%2 else -1
            fields = sign*(2*data['ones'].astype(float)/block**2-1)
        row, curve = rows[task['id']], curves[task['id']]
        assert np.array_equal(times, curve['tau'])
        radius = np.array([np.nan if v is None else v for v in curve['value']])
        valid = droplet_fitting_mask(radius, times, args.xi, row['radius_window'])
        far = row['radius_window'] + min(3*args.xi, task['L']/12)
        report = dict(id=task['id'], parent=task['parent_id'], L=task['L'],
                      radius_window=row['radius_window'], far_reference_inner_radius=far, thresholds=[])
        for threshold in (.9, .99):
            frames = []
            for k, field in enumerate(fields):
                g = component_geometry(field, block, row['radius_window'], far, threshold)
                frames.append(dict(tau=float(times[k]), in_primary_fit=bool(valid[k]), geometry=g))
            selected = [f['geometry'] for f in frames if f['in_primary_fit'] and f['geometry'] is not None]
            report['thresholds'].append(dict(threshold=threshold, frames=frames,
                summary=dict(valid_frames=len(selected),
                    max_fit_outside_window_fraction=max(x['outside_window_fraction'] for x in selected),
                    max_fit_in_far_reference_fraction=max(x['in_far_reference_fraction'] for x in selected),
                    max_fit_block_center_radius=max(x['max_block_center_radius'] for x in selected),
                    fit_frames_outside_window=sum(x['outside_window_fraction']>0 for x in selected),
                    fit_frames_in_far_reference=sum(x['in_far_reference_fraction']>0 for x in selected),
                    any_edge_contact=any(x['touches_box_edge'] for x in selected),
                    all_contain_center=all(x['contains_center_block'] for x in selected))))
        reports.append(report)
        final_fields.append(fields[-1])
    out = root/'analysis'
    result = dict(radius=args.radius, xi=args.xi, rows=reports,
        notes=['Exploratory geometry audit after the primary coefficients were seen; no primary windows, fits, or fates are changed.',
               'Largest 8-connected aligned ordered component, at both fixed block-magnetization thresholds 0.9 and 0.99.',
               'Percentages describe this component, not the error in the density-deficit area estimator.',
               'Components are labeled without periodic joining. Any edge contact is explicitly flagged; such cases cannot establish absence of wrapping.',
               'A safe equimolar radius does not guarantee that rough protrusions remain in the area-measurement disk.'],
        sources_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources+[Path(__file__),root/'analysis/results.json']})
    atomic_json(out/f'droplet_window_audit_R{args.radius}.json', result)
    cols = 4
    fig, axes = plt.subplots((len(reports)+cols-1)//cols, cols,
                             figsize=(12, 6.6), squeeze=False, layout='constrained')
    for ax, report, field in zip(axes.ravel(), reports, final_fields):
        L = report['L']
        im = ax.imshow(field, origin='lower', cmap='RdBu_r', vmin=-1, vmax=1, extent=(0,L,0,L))
        ax.add_patch(Circle((L/2,L/2), report['radius_window'], fill=False, color='#f5bd00', ls='--', lw=1))
        ax.add_patch(Circle((L/2,L/2), report['far_reference_inner_radius'], fill=False, color='.1', ls=':', lw=1))
        summary = report['thresholds'][0]['summary']
        ax.set_title(f"Parent {report['parent']}; max outside disk {100*summary['max_fit_outside_window_fraction']:.2f}%", fontsize=8)
        ax.set_xticks([]);ax.set_yticks([])
    for ax in axes.ravel()[len(reports):]:
        ax.axis('off')
    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=.75, label='Aligned block magnetization')
    fig.suptitle(f'R₀={args.radius}: final morphology and fixed measurement geometry\n'
                 'Gold dashed: area disk; black dotted: inner boundary of far-field reference', fontsize=11)
    fig.supxlabel('Outside fractions use the largest ordered component over all primary fitting times, not only the displayed final map.\n'
                  'They are geometry diagnostics, not corrections to the primary radius estimator.', fontsize=8)
    dest = out/'figures'
    for ext in ('png','pdf'):
        fig.savefig(dest/f'droplet_window_audit_R{args.radius}.{ext}', dpi=170)
    plt.close(fig)
    print(json.dumps([dict(parent=r['parent'], thresholds=[x['summary'] for x in r['thresholds']]) for r in reports], indent=2))


if __name__ == '__main__':
    main()
