"""A small causal timing quench, extending the one-step parent response check."""
import json
from pathlib import Path
from common import seed

HERE=Path(__file__).resolve().parent
all_tasks=[json.loads(x) for x in (HERE/'campaign.jsonl').read_text().splitlines()]
parents=[t for t in all_tasks if t['id'] in [f'macro_parent_r05_{i}' for i in range(5)]]
assert len(parents)==5
tasks=list(parents)
for parent in parents:
    for r in (1,.9,.5,.25):
        name=f"timing_r{r:g}_p{parent['parent_id']}"
        task=dict(parent,id=name,experiment=1,kind='evolve',seed=seed(name),r=r,
                  parent=parent['id'],deps=[parent['id']],tau=200000,frames=40,ppd=10,
                  role='timing_quench',geometry='bulk',preparation_r=.5)
        tasks.append(task)
out=HERE/'timing_quench';out.mkdir(exist_ok=True)
(out/'manifest.jsonl').write_text(''.join(json.dumps(t,sort_keys=True)+'\n' for t in tasks))
print('25 tasks: five previously completed parents and 20 timing quenches')
