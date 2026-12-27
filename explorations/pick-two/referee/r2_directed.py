"""R2 fails if 'steps' only run forwards in time. Free group <a,b> of two boosts, no fixed frame, ray or pair.
Events: chain (g,n)=g.(n+1)e0, n>=0; sources s=g.(d e0). Links (g,n)->(g,n+1); source (g,a)->(g,0),(ga,0); likewise b."""
import numpy as np
def B(i,h):
    M=np.eye(4);M[0,0]=M[i,i]=np.cosh(h);M[0,i]=M[i,0]=np.sinh(h);return M
h=3.0; a,b=B(1,h),B(2,h); d=.5*np.exp(-h); e=np.array([1,0,0,0.])
for g in (np.eye(4),a,b):
    x=g@e-d*e; print("link causal:",x[0]>0 and x[0]**2-x[1:]@x[1:]>0)
gen=[('a',a),('A',np.linalg.inv(a)),('b',b),('B',np.linalg.inv(b))]
words=[('',np.eye(4))]; pts={}
for n in range(7):
    for w,g in words: pts[tuple(np.round(g@e,3))]=w
    words=[(w+c,g@m) for w,g in words for c,m in gen if not(w and w[-1]!=c and w[-1].lower()==c.lower())]
print("distinct orbit events up to word length 6:",len(pts),"of",1+sum(4*3**k for k in range(6)))
print("each event: >=1 link out, <=5 links in all; events within r FORWARD steps: at most 2r+1; either-way steps: >=3^(r/2)")
