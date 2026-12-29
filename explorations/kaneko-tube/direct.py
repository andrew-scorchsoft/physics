"""Separate float replay of the exact construction on a dense integer causal graph."""
import numpy as np
from pathlib import Path
from runpy import run_path
file=Path(__file__).with_name('example.py')
m=run_path(str(file))
def replay(case,cloud):
    points=[[100000,0,0,0]]
    for i,(x,y,u,v) in enumerate(m['XY']):
        t=7520000+200000*i
        w=0 if i<7 else 1 if i<13 else 2
        for j in range(9+w):
            points.append([t-30000,u,v,-30000-j])
        for j in range(40):
            shifts=[(2,-2,0),(2,-1,-1)][case]
            positive=j<20+((27-2*i)*shifts[cloud] if i in [13,14] else 0)
            points.append([t,x,y,(1 if positive else -1)*(30000+j)])
    p=np.asarray(points,dtype=np.int64)
    t=p[:,0]
    graph=(t[:,None]>t)&((t[:,None]-t)**2>sum((x[:,None]-x)**2 for x in p[:,1:].T))
    phi=np.zeros((len(p),2));phi[0,:]=1.
    table=np.array([m['weights'](a) for a in m['RULES']],float).T
    for i,g in enumerate(graph):
        if not i: continue
        for j in np.flatnonzero(g):
            phi[i]+=table[(g&graph[:,j]).sum()]*phi[j]
    T=(24*4200/np.pi)**.25
    pos=p/1e6
    t=pos[:,0]
    tube=np.linalg.norm(pos[:,1:],axis=1)<.4*np.minimum(t,T-t)+.3
    t=t[tube]; phi=phi[tube]
    edges=np.arange(0,T+1e-9,.2);mid=(edges[1:]+edges[:-1])/2
    b=np.digitize(t,edges)-1; med=[]
    for j in range(37,56):
        assert sum(b==j)==40
        med.append(np.median(phi[b==j],axis=0))
    return np.array(med),mid[37:56]
for case in [0,1]:
    samples=[]
    for cloud in range(3):
        med,t=replay(case,cloud)
        samples.append(med)
    avg=np.mean(samples,axis=0)
    wins=[7.5,8.75,10.]
    k=np.array([np.sqrt(np.mean(avg[(t>=a)&(t<a+1.25)]**2,axis=0)) for a in wins])
    slope=np.polyfit(wins,np.log(k),1)[0]
    expected=[[-.0257811,-.0542770],[.0521976,.0108050]][case]
    assert np.max(abs(slope-expected))<5e-8
    print(case,k,slope)
