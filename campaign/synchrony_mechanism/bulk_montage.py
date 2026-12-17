"""Show every completed bulk parent at four physical-time horizons."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import atomic_json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--r', type=float, required=True)
    parser.add_argument('--refresh', type=float, required=True)
    parser.add_argument('--q', type=float, required=True)
    parser.add_argument('--L', type=int, required=True)
    a = parser.parse_args()
    tasks = [json.loads(line) for line in (a.root / 'manifest.jsonl').read_text().splitlines()]
    group = sorted([t for t in tasks if t['kind'] == 'evolve' and t['geometry'] == 'bulk'
                    and (t['r'], t['refresh'], t['q'], t['L']) == (a.r, a.refresh, a.q, a.L)],
                   key=lambda t: t['parent_id'])
    assert group and len({t['parent'] for t in group}) == len(group)
    assert all((a.root / 'done' / f"{t['id']}.json").exists() for t in group), \
        'Wait for every planned bulk control at this parameter setting'
    fig, axes = plt.subplots(len(group), 4, figsize=(9, 2.05 * len(group)),
                             squeeze=False, layout='constrained')
    records = []
    for row, task in enumerate(group):
        with np.load(a.root / 'out' / task['id'] / 'states.blk.npz') as data:
            block = int(data['block'])
            times = data['t'] * task['r']
            indices = [int(np.argmin(abs(times - task['tau'] * f))) for f in (.25, .5, .75, 1.)]
            frames = 2 * data['ones'][indices].astype(float) / block**2 - 1
        for column, (index, frame) in enumerate(zip(indices, frames)):
            ax = axes[row, column]
            im = ax.imshow(frame, cmap='RdBu_r', vmin=-1, vmax=1, origin='lower',
                           interpolation='nearest', extent=(0, a.L, 0, a.L))
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f'τ={times[index]:g}', fontsize=8)
        axes[row, 0].set_ylabel(f"Parent {task['parent_id']}", fontsize=9)
        records.append(dict(id=task['id'], parent=task['parent_id'], block=block,
                            indices=indices, times=[float(times[k]) for k in indices]))
    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=.65, label='Block magnetization')
    fig.suptitle(f'Unseeded bulk: r={a.r:g}, refresh={a.refresh:g}, q={a.q:g}, L={a.L}\n'
                 f'All {len(group)} parents; fixed color scale; physical times', fontsize=11)
    out = a.root / 'analysis/figures'
    out.mkdir(parents=True, exist_ok=True)
    stem = f'bulk_morphology_r{a.r:g}_refresh{a.refresh:g}_q{a.q:.7f}_L{a.L}'
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'{stem}.{ext}', dpi=150)
    plt.close(fig)
    atomic_json(out / f'{stem}.json', dict(rows=records, notes=[
        'Every planned bulk parent is included; there is no selection by activity screen.',
        'Spins are not centered, aligned, transposed or individually normalized.',
        'Each panel uses the saved frame nearest its requested time quarter; actual times are labeled.',
        'These block-averaged maps diagnose spatial ordering, not transition order.']))
    print(out / f'{stem}.png')


if __name__ == '__main__':
    main()
