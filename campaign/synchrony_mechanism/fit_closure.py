"""Fit symmetry-constrained local moment models and freeze held-out predictions.

This tests a proposed closure; it does not assume a successful closure or infer
transition order from polynomial coefficients. Fits use calibration parents only.
"""
import argparse
from contextlib import nullcontext
import hashlib
import json
from pathlib import Path
import numpy as np
import carve
from common import atomic_json
from reduce_micro import average, fields


def basis(m,a,b,r,lam,q,two_fields=True,even=False):
    lap=lambda v: sum(np.roll(v,d,axis) for d in (-1,1) for axis in (0,1))-4*v
    lm=lap(m)/b**2;la=lap(a)/b**2
    grad=sum(((np.roll(m,-1,axis)-np.roll(m,1,axis))/(2*b))**2 for axis in (0,1))
    if even:
        base=[a,a*a,a**3,a*m*m,la,grad,m*lm]
    elif two_fields:
        base=[m*a,m*a*m*m,m*a*a,lm,a*lm,m*la,m*grad]
    else:
        base=[m*(1-m*m),m**3*(1-m*m),m**5*(1-m*m),lm,m*m*lm,m*grad]
    X=np.stack([v.ravel() for v in base],axis=1)
    # Keep coupling basis low order and declared before seeing holdout outcomes.
    return np.concatenate([X*z for z in (1,r,r*r,lam,(q-.044)/.005)],axis=1)


def ridge(X,y,weight,alpha):
    scale=np.sqrt(np.average(X*X,axis=0,weights=weight));scale=np.maximum(scale,1e-14)
    Z=X/scale
    A=Z.T@(weight[:,None]*Z)/weight.sum()
    rhs=Z.T@(weight*y)/weight.sum()
    coef=np.linalg.solve(A+alpha*np.eye(A.shape[0]),rhs)/scale
    return coef


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--manifest',type=Path,required=True);ap.add_argument('--root',type=Path,required=True)
    args=ap.parse_args();root=args.root
    tasks=[json.loads(s) for s in args.manifest.read_text().splitlines()]
    training=[t for t in tasks if t['kind']=='micro' and t['role']=='calibration']
    heldout=[t for t in tasks if t['kind']=='micro' and t['role']=='holdout']
    dest=root/'out'/'freeze_closure';dest.mkdir(parents=True,exist_ok=True)
    if (dest/'freeze.json').exists():
        raise RuntimeError('Predictions already frozen; use a new stage to refit, never overwrite holdout predictions.')
    models={};cv=[]
    cache={}
    for task in training:
        with np.load(root/'out'/task['id']/'micro.npz') as data:
            keys=['tau']+[f'{kind}_{b}' for b in (64,128) for kind in ('initial','delta','cov')]
            cache[task['id']]={key:data[key] for key in keys}
    for b in (64,128):
        for lag in (2,8,32):
            for response in ('m_one','m_two','a_two','var_m','var_a'):
                XX=[];yy=[];ww=[];parents=[]
                for task in training:
                    with nullcontext(cache[task['id']]) as data:
                        m,a=data[f'initial_{b}']
                        k=int(np.argmin(abs(data['tau']-lag)));dt=float(data['tau'][k])
                        X=basis(m,a,b,task['r'],task['refresh'],task['q'],
                                two_fields=response!='m_one',even=response in ('a_two','var_m','var_a'))
                        if response.startswith('var'):
                            idx=0 if response=='var_m' else 2
                            v=data[f'cov_{b}'][k,idx]/dt
                            y=np.log(np.maximum(v,1e-14)/np.maximum(a,1e-6)).ravel()
                            mask=a.ravel()>.002
                            # Add constant for log noise; Z2-even basis otherwise.
                            X=np.column_stack([np.ones(len(X)),X])
                        else:
                            idx=1 if response=='a_two' else 0
                            y=(data[f'delta_{b}'][k,idx]/dt).ravel()
                            mask=np.ones(len(y),bool)
                        X=X[mask];y=y[mask]
                        XX.append(X);yy.append(y);ww.append(np.full(len(y),1/max(1,len(y))))
                        parents.extend([task['parent_id']]*len(y))
                X=np.concatenate(XX);y=np.concatenate(yy);w=np.concatenate(ww);parent=np.array(parents)
                train=parent<20;valid=~train
                choices=[]
                for alpha in (1e-5,1e-4,1e-3,.01,.1,1):
                    c=ridge(X[train],y[train],w[train],alpha)
                    err=float(np.average((X[valid]@c-y[valid])**2,weights=w[valid]))
                    choices.append((err,alpha))
                error,alpha=min(choices)
                coef=ridge(X,y,w,alpha)
                key=f'b{b}_lag{lag}_{response}'
                models[key]=coef
                cv.append(dict(key=key,alpha=alpha,validation_mse=error,
                               validation_null_mse=float(np.average(y[valid]**2,weights=w[valid])),n=len(y)))
                print(key,'alpha',alpha,'parent validation MSE',error,flush=True)
    np.savez_compressed(dest/'model.npz',**models)
    # Generate predictions from initial states BEFORE any held-out micro run.
    from runner import prepare
    hashes={}
    for task in heldout:
        d=root/'out'/task['id'];d.mkdir(parents=True,exist_ok=True)
        initial=d/'initial.ckpt'
        if not initial.exists():
            prepare(task,root,initial)
        _,g,_=carve.read(initial);m,a=fields(g);out={}
        for b in (64,128):
            mb,ab=average(m,b),average(a,b)
            for lag in (2,8,32):
                for response in ('m_one','m_two','a_two','var_m','var_a'):
                    key=f'b{b}_lag{lag}_{response}'
                    X=basis(mb,ab,b,task['r'],task['refresh'],task['q'],response!='m_one',
                            response in ('a_two','var_m','var_a'))
                    if response.startswith('var'):
                        X=np.column_stack([np.ones(len(X)),X])
                        pred=np.exp(np.clip(X@models[key],-40,10))*ab.ravel()
                    else:
                        pred=X@models[key]
                    out[key]=pred.reshape(mb.shape).astype(np.float32)
        np.savez_compressed(d/'prediction.npz',**out)
        hashes[task['id']]=hashlib.sha256((d/'prediction.npz').read_bytes()).hexdigest()
    atomic_json(dest/'freeze.json',dict(model_sha256=hashlib.sha256((dest/'model.npz').read_bytes()).hexdigest(),
                 training_ids=[t['id'] for t in training],heldout_predictions=hashes,validation=cv,
                 limitations='Finite-lag local closure test. Successful short-time prediction alone does not establish macroscopic order or a complete mechanism.'))
    print('PREDICTIONS_FROZEN',len(heldout),flush=True)


if __name__=='__main__':
    main()
