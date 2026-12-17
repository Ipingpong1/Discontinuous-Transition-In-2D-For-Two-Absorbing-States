"""A stale missing-completion observation cannot start the same task twice."""
from concurrent.futures import ProcessPoolExecutor
import fcntl
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from dispatch import try_claim,release_claim,busy_task_locks


def attempt(root):
    # Deliberately act as though done.json is missing on every attempt.
    return try_claim(Path(root),'same_task',dict(test=True))


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:
        with ProcessPoolExecutor(max_workers=8) as pool:
            assert sum(pool.map(attempt,[folder]*32))==1
        assert not attempt(folder)  # Still sealed after the owner has exited.
        release_claim(folder,'same_task')  # Explicit interrupted-task recovery.
        assert attempt(folder)
        locks=Path(folder)/'locks';locks.mkdir()
        with (locks/'same_task').open('w') as handle:
            fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
            assert busy_task_locks(folder,['same_task','imported_parent'])==['same_task']
        assert not busy_task_locks(folder,['same_task','imported_parent'])
    print('PERSISTENT_ATOMIC_CLAIM_CHECK_PASSED')
