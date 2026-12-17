"""Conditional moments, bond events and local fields from independent short clones.

Outputs retain parent identity; blocks and clones are never treated as independent
parent configurations when estimating parameter uncertainty.
"""
import argparse
from pathlib import Path
import numpy as np
from common import probabilities


def average(x, b):
    h, w = x.shape
    return x.reshape(h//b, b, w//b, b).mean(axis=(1, 3), dtype=np.float64)


def fields(g):
    return 2*g.astype(np.float32)-1, ((g != np.roll(g, -1, 0)).astype(np.float32) + (g != np.roll(g, -1, 1)))/2


def exact(g, q, r):
    s, activity = fields(g)
    j = np.zeros(g.shape, np.uint8)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dx or dy:
                j += g != np.roll(g, (dy, dx), (0, 1))
    # Match the simulator's quantisation, including partial synchrony.
    p = np.floor(np.array(probabilities(q, r))*2**32 + .5)/2**32
    w = p[j]/r
    dm = -2*s*w
    var = 4*w*(1-r*w)
    da0 = np.zeros(g.shape, np.float64)
    pair = np.zeros((2, 9, 9), np.int64)
    pair_term = np.zeros(2)
    for axis in (0, 1):
        sn, wn, jn = (np.roll(x, -1, axis) for x in (s, w, j))
        product = s*sn
        da0 += product*(w+wn-2*r*w*wn)/2
        unlike = (product < 0)
        pair += np.bincount((unlike.astype(int)*81+j*9+jn).ravel(), minlength=162).reshape(2,9,9)
        for kind in (0, 1):
            pair_term[kind] += (product*w*wn*(unlike == kind)).mean()
    return dict(m=s, a=activity, dm=dm, da=da0, variance_rate=var,
                j_hist=np.bincount(j.ravel(), minlength=9), pair_hist=pair,
                pair_term=pair_term, j_signed=np.bincount(j.ravel(), weights=s.ravel(), minlength=9))


def reduce(path, output, q, r, refresh):
    with open(path, 'rb') as f:
        header = np.fromfile(f, '<u8', 4)
        if header[0] != 0x314F5243494D4E44:
            raise ValueError('bad micro header')
        L, nc, nt = map(int, header[1:])
        times = np.fromfile(f, '<u8', nt)
        nbytes = L*L//8
        def read():
            data = f.read(nbytes)
            if len(data) != nbytes:
                raise ValueError('truncated clone file')
            return np.unpackbits(np.frombuffer(data, np.uint8), bitorder='little').reshape(L,L)
        initial = read()
        e = exact(initial, q, r)
        bs = [b for b in (32, 64, 128, 256) if L//b >= 4]
        out = dict(L=L, times=times, tau=times*r, r=r, q=q, refresh=refresh,
                   j_hist=e['j_hist'], j_signed=e['j_signed'], pair_hist=e['pair_hist'], pair_term=e['pair_term'])
        # Clone-level global observations allow lag covariance and noise estimates.
        global_values = np.zeros((nc, nt, 2))
        event = np.zeros((nc, 4))  # created, destroyed, double-like, double-unlike
        for b in bs:
            n = L//b
            out[f'initial_{b}'] = np.stack([average(e[k], b) for k in ('m', 'a')])
            out[f'exact_{b}'] = np.stack([average(e[k], b) for k in ('dm', 'da', 'variance_rate')])
            out[f'sum_{b}'] = np.zeros((nt, 2, n, n))
            out[f'second_{b}'] = np.zeros((nt, 3, n, n))
        for c in range(nc):
            for k in range(nt):
                g = read(); m, a = fields(g)
                global_values[c,k] = m.mean(dtype=np.float64), a.mean(dtype=np.float64)
                if k == 0:
                    flip = g != initial
                    for axis in (0,1):
                        oldbond = initial != np.roll(initial,-1,axis)
                        newbond = g != np.roll(g,-1,axis)
                        double = flip & np.roll(flip,-1,axis)
                        event[c] += np.array([(newbond & ~oldbond).mean(), (oldbond & ~newbond).mean(),
                                              (double & ~oldbond).mean(), (double & oldbond).mean()])/2
                for b in bs:
                    v = np.stack([average(m,b),average(a,b)]) - out[f'initial_{b}']
                    out[f'sum_{b}'][k] += v
                    out[f'second_{b}'][k] += np.stack([v[0]**2, v[0]*v[1], v[1]**2])
        if f.read(1):
            raise ValueError('unexpected trailing clone data')
    for b in bs:
        mean = out.pop(f'sum_{b}')/nc
        second = out.pop(f'second_{b}')/nc
        cov = (second - np.stack([mean[:,0]**2,mean[:,0]*mean[:,1],mean[:,1]**2],axis=1))*nc/(nc-1)
        out[f'delta_{b}'] = mean.astype(np.float32)
        out[f'cov_{b}'] = cov.astype(np.float32)
    out.update(global_values=global_values, global_initial=[e['m'].mean(),e['a'].mean()], events=event,
               exact_global=[e['dm'].mean(),e['da'].mean(),e['variance_rate'].sum()/L**4], clones=nc)
    output = Path(output)
    tmp = output.with_suffix('.tmp.npz')
    np.savez_compressed(tmp, **out)
    tmp.replace(output)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('input', type=Path); ap.add_argument('output', type=Path)
    ap.add_argument('--q', type=float, required=True); ap.add_argument('--r', type=float, required=True)
    ap.add_argument('--refresh', type=float, default=0)
    a = ap.parse_args()
    reduce(a.input,a.output,a.q,a.r,a.refresh)
