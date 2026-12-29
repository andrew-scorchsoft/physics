"""Replay the published and scripted Table 8 groups. No external code is copied.
python table8.py /tmp/benchmark.so /tmp/kan/paper_code
"""
from pathlib import Path
import ctypes as ct
import sys
import numpy as np
from score import run, batch, slope, sha256, DIGEST


def replay(rule, T, data):
    out = []
    for i in range(3):
        runs = [run(T,t,r,p[:,i]) for t,r,p in data]
        y = batch(T,runs)[0]
        out.append(slope(y,1,len(y)))
        if i==0:
            times,medians = [],[]
            for k in sorted(set().union(*(r['med'] for r in runs))):
                x = (k*.2+(k+1)*.2)/2
                if 2.5<x<T-.5:
                    times.append(x)
                    medians.append(np.mean([r['med'][k][0] for r in runs if k in r['med']]))
            osc = fit_osc(np.array(times),np.array(medians))
    print(rule,'BD,K5,K7',*(round(float(v),6) for v in out),'BD oscillation',
          *(round(float(v),6) for v in osc),flush=True)


if __name__=='__main__':
    root = Path(sys.argv[2]).resolve()
    sys.path.insert(0,str(root/'code'))
    import retard
    from retard_analyze2 import fit_osc
    lib = ct.CDLL(sys.argv[1]).solve
    lib.argtypes = [ct.c_int]+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C')]*5+[ct.c_int]
    lib.restype = None
    f = root/'data/win/retard_3000_0.03_16.npz'
    assert sha256(f.read_bytes()).hexdigest()==DIGEST
    with np.load(f,allow_pickle=True) as z:
        replay('archive 16',float(z['T']),list(zip(z['t'],z['r'],z['pn'])))
    for nk,eps,num,seed in [(3000,.3,6,13),(3000,.1,4,15),(1000,.03,4,14),
                            (1000,.03,8,18),(1000,.01,3,17)]:
        T = (24*nk/np.pi)**.25
        rng = np.random.default_rng(seed)
        rows = []
        for j in range(num):
            p = retard.sprinkle_diamond(T,1/eps,rng)
            n = len(p)
            count,_,F = retard.tables(eps,n+1)
            w = count.reshape(3,n+1).T/F
            field = np.zeros((n,3,2,3))
            lib(n,p,np.ascontiguousarray(w[:,1:]),np.repeat(w[:,0],2),np.zeros(16),field,5)
            assert np.isfinite(field).all() and (field[:,1,0,:]==field[:,1,1,:]).all()
            f = np.column_stack([field[:,1,0,0],field[:,0,:,0]])
            rows.append((p[:,0],np.linalg.norm(p[:,1:],axis=1),f))
        replay(f'{nk} {eps} {num} seed {seed}',T,rows)
