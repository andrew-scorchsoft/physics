"""Sufficient statistics for each whole cloud. python reduce.py RAW_DIRECTORY OUTPUT"""
import sys
from pathlib import Path
import numpy as np
from simulate import DESIGN, height


def windows(nk):
    T = height(nk)
    edges = np.arange(0,T+1e-9,.2)
    mid = (edges[1:]+edges[:-1])/2
    start = np.arange(2.5,T-.5-1.2,1.25)
    return edges,mid,start


def masks(nk):
    yield nk,'tube'
    yield nk,'fixed'
    for small in (3000,1000):
        if nk>small:
            yield small,'tube'


def summarise(t,r,val,nk,mask):
    T = height(nk)
    edge,mid,start = windows(nk)
    tube = (r<T-t)&(r<t)
    tube &= r < (1. if mask=='fixed' else .4*np.minimum(t,T-t)+.3)
    ti = t[tube]
    idx = np.searchsorted(ti,edge)
    f = val[tube].reshape(len(ti),18)
    med = np.full((len(mid),2,18),np.nan)
    for i,(a,b) in enumerate(zip(idx,idx[1:])):
        if b-a>=2:
            med[i] = np.median(f[a:b],axis=0),np.median(abs(f[a:b]),axis=0)
    rows,counts,zeros = [],[],[]
    for x in start:
        a,b = np.searchsorted(ti,[x,x+1.25])
        y = np.abs(f[a:b])
        assert np.isfinite(y).all()
        counts.append(b-a)
        zeros.append((y==0).sum(axis=0))
        if b==a:
            rows.append(np.full((2,18),np.nan))
            continue
        rows.append([np.exp(np.log(np.maximum(1e-100,y)).mean(axis=0)),
                     np.sqrt((y*y).mean(axis=0))])
    return dict(med=med,occ=np.diff(idx),raw=np.array(rows),n=np.array(counts),
                zeros=np.array(zeros))


def save(raw,out,nk,eps,first):
    ans = {}
    for seed in range(first,first+3):
        with np.load(raw/f'{seed}.npz',allow_pickle=False) as src:
            t,r,val = src['t'],src['r'],src['field']
            assert float(src['eps'])==eps and int(src['nk'])==nk
            assert np.isfinite(val).all() and (np.diff(t)>0).all()
            assert (r<np.minimum(t,height(nk)-t)).all()
            ans[f'layer{seed}'] = [len(t),int((t<1).sum()),int((t<.7).sum())]
            for sub,mask in masks(nk):
                for k,v in summarise(t,r,val,sub,mask).items():
                    ans.setdefault(f'{sub}_{mask}_{k}',[]).append(v)
    out.mkdir(exist_ok=True)
    np.savez_compressed(out/f'{first}.npz',**ans)


if __name__=='__main__':
    raw,out = map(Path,sys.argv[1:])
    for eps,nk,base,total in DESIGN:
        for first in range(base,base+total,3):
            save(raw,out,nk,eps,first)
