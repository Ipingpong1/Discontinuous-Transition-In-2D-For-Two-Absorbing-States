"""Exercise provenance failures that must prevent a completed-run audit."""
import hashlib
import json
from pathlib import Path
import struct
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit_checkpoints import audit


with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary) / 'run'
    build = Path(temporary) / 'build'
    build.mkdir()
    for name in ('dnsim_gpu', 'micro'):
        (build / name).write_bytes(name.encode())
    (build / 'VALIDATED').write_text(''.join(
        f'{hashlib.sha256((build/name).read_bytes()).hexdigest()}  {build/name}\n'
        for name in ('dnsim_gpu', 'micro')))
    for name in ('out/task', 'done', 'failed', 'locks'):
        (root / name).mkdir(parents=True)
    task = dict(id='task', kind='evolve', L=64, r=.5, tau=10, parent='parent')
    (root / 'manifest.jsonl').write_text(json.dumps(task) + '\n')
    folder = root / 'out/task'
    (folder / 'task.json').write_text(json.dumps(task))
    marker = dict(id='task', task_sha256=hashlib.sha256(json.dumps(task, sort_keys=True).encode()).hexdigest())
    (root / 'done/task.json').write_text(json.dumps(marker))
    initial = b'DNSIM1\0\0' + struct.pack('<QQQ', 64, 64, 0) + bytes(512)
    final = b'DNSIM1\0\0' + struct.pack('<QQQ', 64, 64, 20) + bytes(512)
    (folder / 'initial.ckpt').write_bytes(initial)
    (folder / 'final.ckpt').write_bytes(final)
    (folder / 'series.txt').write_text('# done t_end 20 absorbed 0\n')
    assert audit(root, build)['all_checkpoints_verified']

    for invalid in (final[:-1], b'NOTVALID' + final[8:], final[:8] + struct.pack('<QQQ', 64, 64, 19) + final[32:]):
        (folder / 'final.ckpt').write_bytes(invalid)
        assert not audit(root, build)['all_checkpoints_verified']
    (folder / 'final.ckpt').write_bytes(final)
    (folder / 'initial.ckpt').write_bytes(final)
    assert not audit(root, build)['all_checkpoints_verified']
    (folder / 'initial.ckpt').write_bytes(initial)

    # An early absorbed trajectory is complete only if its end/checkpoint agree.
    (folder / 'final.ckpt').write_bytes(final[:8] + struct.pack('<QQQ', 64, 64, 7) + final[32:])
    (folder / 'series.txt').write_text('# done t_end 7 absorbed 1\n')
    assert audit(root, build)['all_checkpoints_verified']
    (folder / 'series.txt').write_text('# done t_end 7 absorbed 0\n')
    assert not audit(root, build)['all_checkpoints_verified']
    (folder / 'series.txt').write_text('# done t_end 7 absorbed 1\n')

    (root / 'done/unknown.json').write_text('{}')
    assert not audit(root, build)['all_checkpoints_verified']
    (root / 'done/unknown.json').unlink()
    (build / 'micro').write_bytes(b'changed executable')
    assert not audit(root, build)['all_checkpoints_verified']

print('CHECKPOINT_AUDIT_TESTS_PASS')
