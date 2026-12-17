"""Persistent server-atomic claims for workers on different NFS clients.

Completed claims stay in place. A normal interruption releases its claim for
checkpoint resumption; a hard-killed worker leaves a claim for explicit recovery.
Existence/stat caches are never used to decide whether a new claim succeeded.
"""
import fcntl
import shutil
from pathlib import Path
from common import atomic_json


def try_claim(root,name,owner):
    assert Path(name).name==name
    parent=Path(root)/'claims'
    try:
        parent.mkdir()
    except FileExistsError:
        pass
    path=parent/name
    try:
        path.mkdir()
    except FileExistsError:
        return False
    try:
        atomic_json(path/'owner.json',owner)
    except BaseException:
        shutil.rmtree(path)
        raise
    return True


def release_claim(root,name):
    shutil.rmtree(Path(root)/'claims'/name)


def busy_task_locks(root,names):
    """Read-only quiescence check; completed persistent claims prevent re-entry."""
    busy=[]
    for name in names:
        try:
            # NFS implements exclusive flock as a write-range lock, requiring
            # a writable descriptor. Opening r+b neither creates nor writes it.
            handle=(Path(root)/'locks'/name).open('r+b')
        except FileNotFoundError:
            continue  # Imported complete parents need not have local locks.
        with handle:
            try:
                fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:
                busy.append(name)
    return busy
