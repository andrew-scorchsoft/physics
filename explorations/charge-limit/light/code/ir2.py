from ir1 import *; import sys
# hairy scale-invariant branch at given q/q_W: a against the scalar on the axis
for rq in map(float,sys.argv[1:]):
    q=2*rq; P0,w0=.75,.9; best=None; L=[]; prev=[]
    for F0 in np.r_[.02,.05,.1:1.65:.05]:
        g=[P0,w0] if len(prev)<2 else list(2*np.array(prev[-1])-np.array(prev[-2])); ok,x,o=solve(F0,q,*g)
        if not ok: ok,x,o=solve(F0,q,P0,w0)
        if not ok: print('stop at Phi0',F0); break
        P0,w0=x; prev.append(x) if F0>=.1 else None; L.append((F0,o['a'],P0,w0,o['cond']))
    print('q/qW',rq,' (Phi0,a,P0):',' '.join('(%.2f,%.4f,%.3g)'%l[:3] for l in L),flush=True)
