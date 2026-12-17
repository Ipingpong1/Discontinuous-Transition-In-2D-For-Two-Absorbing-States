"""Interrupt a real simulation, resume it, and verify exact final-state equality."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
from dispatch import release_claim


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--build',type=Path,required=True)
    a=ap.parse_args();build=a.build.resolve()
    task=dict(id='recovery_parent',kind='parent',experiment=1,L=512,tau=1000000,
              r=1.,q=.06,refresh=0.,seed=273,geometry='bulk',deps=[],ppd=0)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(prefix='dn-runner-recovery-') as folder:
        roots=[Path(folder)/name for name in ('interrupted','reference')]
        for root in roots:
            root.mkdir();(root/'manifest.jsonl').write_text(json.dumps(task)+'\n')
        def cmd(root,binary=build):
            return [sys.executable,str(HERE/'runner.py'),'--root',str(root),
                    '--build',str(binary),'--budget','180']
        root=roots[0];dest=root/'out'/task['id']
        with (root/'worker.log').open('w') as log:
            process=subprocess.Popen(cmd(root),stdout=log,stderr=subprocess.STDOUT,env=env)
            deadline=time.monotonic()+90
            try:
                while not (dest/'restart.ckpt').exists():
                    assert process.poll() is None,'Simulation finished before interruption'
                    assert time.monotonic()<deadline,'No checkpoint appeared'
                    time.sleep(.02)
                process.send_signal(signal.SIGUSR1)
                assert process.wait(timeout=30)==0
            finally:
                if process.poll() is None:process.kill();process.wait()
        assert not (root/'claims'/task['id']).exists(),'Graceful stop leaked claim'
        assert not list((root/'done').glob('*'))
        assert not list((root/'failed').glob('*'))
        subprocess.run(cmd(root),check=True,env=env)
        subprocess.run(cmd(roots[1]),check=True,env=env)
        assert digest(dest/'final.ckpt')==digest(roots[1]/'out'/task['id']/'final.ckpt')
        hashes={name:digest(dest/name) for name in ('final.ckpt','series.txt')}
        (root/'done'/f"{task['id']}.json").unlink();release_claim(root,task['id'])
        result=subprocess.run(cmd(root,Path('/nonexistent-build-for-recovery-test')),
                              check=True,capture_output=True,text=True,env=env)
        assert 'RECOVER_COMPLETE_OUTPUT' in result.stdout
        assert hashes=={name:digest(dest/name) for name in hashes}
    print('INTERRUPTION_RESUMPTION_AND_UNCOMMITTED_OUTPUT_RECOVERY_PASSED')


if __name__=='__main__':main()
