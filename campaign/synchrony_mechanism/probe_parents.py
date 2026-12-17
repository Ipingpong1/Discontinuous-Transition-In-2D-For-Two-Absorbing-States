"""Independent one-step simulation check of exact saved-parent responses."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import numpy as np
from common import atomic_json,ftab,seed

ap=argparse.ArgumentParser();ap.add_argument('--parents',type=Path,required=True)
ap.add_argument('--binary',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
ap.add_argument('--replicas',type=int,default=4)
a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,DNSIM_REFRESH='0',OMP_NUM_THREADS='2')
env.pop('DNSIM_COLORED_ZERO',None)
rows=[]
for folder in sorted(a.parents.iterdir()):
    if not (folder/'final.ckpt').exists():continue
    task=json.loads((folder/'task.json').read_text())
    with open(folder/'final.ckpt','rb') as f:
        f.read(8);Lx,Ly,t=map(int,np.fromfile(f,'<u8',3))
    for r in (1,.9,.5,.25):
        for replica in range(a.replicas):
            name=f"{task['id']}_r{r:g}_c{replica}"
            output=a.out/(name+'.txt')
            cmd=[str(a.binary.resolve()),'--Lx',str(Lx),'--Ly',str(Ly),'--T',str(t+1),
                 '--load',str((folder/'final.ckpt').resolve()),'--ftab',ftab(task['q'],r),
                 '--seed',str(seed('parent_probe_'+name)),'--ppd','0','--every','0','--out',str(output.resolve())]
            if not output.exists() or '# done' not in output.read_text()[-1000:]:
                subprocess.run(cmd,env=env,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            data=np.loadtxt(output)
            assert len(data)==2 and data[1,0]-data[0,0]==1
            rows.append(dict(parent=task['id'],source_r=task['r'],q=task['q'],r=r,replica=replica,
                             rho_drift=float((data[1,2]-data[0,2])/r),dm_rate=float(2*(data[1,1]-data[0,1])/r)))
        print(task['id'],r,flush=True)
atomic_json(a.out/'observed.json',dict(description='One-step local GPU validation on saved HPC parent configurations; independent replicas.',rows=rows))
