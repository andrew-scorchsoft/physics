"""Massless spectrum on the locus where a vector f of I is purely right-moving: neutral part plus states with momentum along f."""
import sys
from rsym import *
def full(s,i,j,fv=None):
    base=list(s.ax); 
    if fv is not None: s.ax=base+[fv]
    ex=[3] if fv is not None else []
    S=s.secs(i,j); T=lambda sec,a,b,ax:np.array(s.count(sec,a,b,ax))
    out={'-1':(sum(T(S['-1'],1,b,[0,1,2]+ex) for b in (0,1))+sum(T(S[x],2,b,[a]+ex) for a,x in enumerate('ijk') for b in (1,3)))/8}
    for a,x in enumerate('ijk'): out[x]=sum(T(S[x],1,b,[a]+ex) for b in range(4))/4
    s.ax=base
    return {x:(round(v[1].real/4,3),round(v[0].real/4,3)) for x,v in out.items()}
if __name__=='__main__':
    s=Setup(*FR['5d-111p']); e4=[0]*9+[1]; e4=[0]*s.N; e4[-1]=1
    for t,(k,i,j) in enumerate(s.lifts()):
        if len(sys.argv)>1 and str(t) not in sys.argv[1:]: continue
        if not all(s.levelmatch(x) for x in s.secs(i,j).values()): continue
        A,B=full(s,i,j),full(s,i,j,e4); tot=lambda D:(5+sum(v[0] for v in D.values()),sum(v[1] for v in D.values()))
        print(t,'generic (nV,nH)',tot(A),A,'| e4 locus',tot(B),B,flush=True)
