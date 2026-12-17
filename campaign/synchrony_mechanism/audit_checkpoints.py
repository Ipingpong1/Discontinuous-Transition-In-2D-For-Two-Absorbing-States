"""Read-only checkpoint/build audit to run where the large states are stored.

This complements audit_outputs.py; it does not replace the compact-data audit
or scientific review. The only write is the requested JSON audit report.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import struct
import time

from common import atomic_json
from dispatch import busy_task_locks


def checkpoint_header(path, L, sweeps):
    with path.open('rb') as handle:
        header = handle.read(32)
    assert len(header) == 32, 'Incomplete checkpoint header'
    assert header[:8] == b'DNSIM1\0\0', 'Unexpected checkpoint magic'
    assert struct.unpack('<QQQ', header[8:]) == (L, L, sweeps), 'Checkpoint dimensions/time mismatch'
    assert path.stat().st_size == 32 + L * L // 8, 'Checkpoint byte count mismatch'
    return dict(L=L, sweeps=sweeps, bytes=path.stat().st_size)


def audit(root, build):
    manifest = root / 'manifest.jsonl'
    tasks = [json.loads(line) for line in manifest.read_text().splitlines()]
    names = {task['id'] for task in tasks}
    markers = {p.stem: p for p in (root / 'done').glob('*.json')}
    issues = []
    if len(names) != len(tasks):
        issues.append(dict(error='Duplicate manifest task identifiers'))
    for name in sorted(set(markers) - names):
        issues.append(dict(id=name, error='Unknown completion marker'))
    checked = []
    initials = []
    for task in tasks:
        name = task['id']
        if name not in markers:
            continue
        try:
            marker = json.loads(markers[name].read_text())
            expected = hashlib.sha256(json.dumps(task, sort_keys=True).encode()).hexdigest()
            assert marker['id'] == name and marker['task_sha256'] == expected, 'Completion identity/hash mismatch'
            folder = root / 'out' / name
            assert json.loads((folder / 'task.json').read_text()) == task, 'Recorded task mismatch'
            if task['kind'] in ('parent', 'evolve'):
                ends = re.findall(r'^# done t_end (\d+) absorbed (\d+)', (folder / 'series.txt').read_text(), re.M)
                assert len(ends) == 1, 'Expected one simulator completion record'
                end, absorbed = map(int, ends[0])
                target = round(task['tau'] / task['r'])
                assert 0 <= end <= target and (end == target or absorbed == 1), 'Incomplete simulation'
                checked.append(dict(id=name, **checkpoint_header(folder / 'final.ckpt', task['L'], end)))
            if task.get('parent') and task['kind'] in ('evolve', 'micro'):
                initials.append(dict(id=name, **checkpoint_header(folder / 'initial.ckpt', task['L'], 0)))
        except Exception as exc:
            issues.append(dict(id=name, error=str(exc)))
    binaries = []
    try:
        validation = build / 'VALIDATED'
        expected_names = {'dnsim_gpu', 'micro'}
        for line in validation.read_text().splitlines():
            digest, filename = line.split(maxsplit=1)
            path = Path(filename.lstrip('*'))
            if not path.is_absolute():
                path = build / path
            assert path.resolve().parent == build.resolve(), 'Validated binary outside requested build'
            actual = hashlib.sha256(path.read_bytes()).hexdigest()
            assert actual == digest, f'Validated binary changed: {path.name}'
            binaries.append(dict(name=path.name, sha256=actual))
        assert len(binaries) == 2 and {x['name'] for x in binaries} == expected_names, 'Incomplete validated binary list'
        build_validated = True
    except Exception as exc:
        build_validated = False
        issues.append(dict(error=f'Build audit: {exc}'))
    missing = sorted(names - set(markers))
    failed = sorted(p.stem for p in (root / 'failed').glob('*.json'))
    busy = busy_task_locks(root, names & set(markers))
    return dict(checked_at=time.time(), manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
                total=len(tasks), completed_markers=len(markers),
                verified_completed_checkpoints=len(checked), checkpoints=checked,
                verified_initial_checkpoints=len(initials), initial_checkpoints=initials,
                build_validated=build_validated, binaries=binaries, missing=missing,
                failed=failed, issues=issues, busy_completed_tasks=busy,
                all_checkpoints_verified=not missing and not failed and not issues and not busy,
                scope='Checkpoint headers, byte counts, task provenance and validated binary hashes. Compact measurements, prediction timing and scientific interpretation need separate checks.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--require-complete', action='store_true')
    args = parser.parse_args()
    report = audit(args.root, args.build)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.output, report)
    print(json.dumps({k: report[k] for k in ('total', 'completed_markers', 'verified_completed_checkpoints',
                     'verified_initial_checkpoints', 'build_validated', 'issues', 'all_checkpoints_verified')}))
    if report['issues'] or report['failed'] or report['busy_completed_tasks'] or (args.require_complete and not report['all_checkpoints_verified']):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
