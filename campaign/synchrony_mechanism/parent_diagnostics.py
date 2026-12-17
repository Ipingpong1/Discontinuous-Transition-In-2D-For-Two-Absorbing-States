"""Exact one-step response from neighbourhood histograms of saved parents.

Counts use periodic boundary conditions and row halos. This is a conditional
response at a fixed configuration, not a new steady-state or transition test.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import carve
from common import probabilities,atomic_json


def histogram(g,chunk=256):
    H,W=g.shape
    counts=np.zeros(9,np.int64);signed=np.zeros(9,np.int64)
    pairs=np.zeros((2,9,9),np.int64)
    for y in range(0,H,chunk):
        n=min(chunk,H-y)
        z=g[np.arange(y-2,y+n+2)%H]
        j=np.zeros_like(z)
        for dy in (-1,0,1):
            for dx in (-1,0,1):
                if dx or dy:j+=z!=np.roll(z,(dy,dx),(0,1))
        core=slice(2,2+n)
        jc=j[core];spins=2*z[core].astype(np.int8)-1
        counts+=np.bincount(jc.ravel(),minlength=9)
        signed+=np.bincount(jc.ravel(),weights=spins.ravel(),minlength=9).astype(np.int64)
        for axis in (0,1):
            neighbor=np.roll(z,-1,axis)[core]
            jn=np.roll(j,-1,axis)[core]
            labels=(z[core]!=neighbor).astype(np.int16)*81+jc*9+jn
            pairs+=np.bincount(labels.ravel(),minlength=162).reshape(2,9,9)
    assert counts.sum()==H*W and pairs.sum()==2*H*W
    return counts,signed,pairs


def response(counts,signed,pairs,q,r):
    N=counts.sum()
    p=np.floor(np.array(probabilities(q,r))*2**32+.5)/2**32
    w=p/r;prod=w[:,None]*w[None,:]
    singles=w[:,None]+w[None,:]
    sign=np.array([1,-1])[:,None,None]
    linear=float(np.sum(sign*pairs*singles)/(2*N))
    slope=float(-np.sum(sign*pairs*prod)/N)
    return dict(q=q,r=r,rho=float(pairs[1].sum()/(2*N)),m=float(signed.sum()/N),
                dm_rate=float(-2*np.sum(signed*w)/N),
                dm_variance_rate=float(4*np.sum(counts*w*(1-r*w))/N**2),
                rho_single_flip_drift=linear,rho_pair_slope=slope,
                rho_pair_correction=r*slope,rho_drift=linear+r*slope,
                double_like_rate=float(r*np.sum(pairs[0]*prod)/(2*N)),
                double_unlike_rate=float(r*np.sum(pairs[1]*prod)/(2*N)))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--parents',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();out=[]
    for folder in sorted(args.parents.iterdir()):
        checkpoint=folder/'final.ckpt';metadata=folder/'task.json'
        if not checkpoint.exists() or not metadata.exists():continue
        task=json.loads(metadata.read_text())
        _,g,t=carve.read(checkpoint)
        counts,signed,pairs=histogram(g)
        for r in (1,.9,.5,.25):
            row=response(counts,signed,pairs,task['q'],r)
            row.update(parent=task['id'],source_r=task['r'],source_q=task['q'],L=task['L'],source_t=t)
            out.append(row)
        print(task['id'],json.dumps([x for x in out[-4:]]),flush=True)
    atomic_json(args.out,dict(description='Exact conditional one-step responses of saved parents; not steady-state outcomes under a changed r.',rows=out))


if __name__=='__main__':main()
