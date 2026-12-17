"""Shared campaign definitions; physical time is r times the macro sweep count."""
import hashlib
import json
from pathlib import Path


def probabilities(q, r=1):
    return [r * (.25 * (j in (3, 6, 7, 8)) + .5 * j / 8 + (q if j == 2 else 0)) for j in range(9)]


def ftab(q, r=1):
    w = probabilities(q, r)
    return ','.join(format(p, '.17g') for p in w) + ';' + ','.join(format(p, '.17g') for p in w[::-1])


def seed(name):
    return int.from_bytes(hashlib.sha256(('sync-mechanism-v1:' + name).encode()).digest()[:8], 'little')


def atomic_json(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)
