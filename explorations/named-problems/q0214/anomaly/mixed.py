"""Absolute anomaly bits in frame 111 for Q8_R, and for the six diagonal groups Q8_phi={L_q R_phi(q)}, phi in S3.
The mixed class lives in H^2(Q8,Z) x H^2(Q8,Z) = Z2^4. It is invisible on cyclic subgroups and fully detected by the six bits."""
import sys
from closure import *
from collections import Counter
def traces_R(s,Ri,Rj):
    """(1,-1,i,j,k) traces of R on the ground states of the R_{-1} sector at each momentum in I, other-chirality doublet divided out"""
    old=s.secs
    def secs(i,j):
        S={'-1':Sector(s.L,i*i,[h,h,z,z],[z]*4,2)}
        for nm,g in (('i',i),('j',j),('k',i*j)): S[nm]=Sector(s.L,g,[q,q,z,z],[z]*4,4)
        return S
    s.secs=secs; t=D_traces(s,Ri,Rj,box=1); s.secs=old; return t
def vac(s,g):
    """trace of g on the momentum-zero (NS-,NS-) vacuum of the g^2 sector, g=L_a R_b; and the same with 1 inserted"""
    sec=Sector(s.L,g,[h,z,z,z],[h,z,z,z],4); s2=Sector(s.L,g*g,[2*h,z,z,z],[2*h,z,z,z],2); out=[]
    for S,a,b in ((s2,1,0),(s2,1,1),(sec,2,1)):
        c,l,r=S.transform(a,b); e0=F(-1,2)
        v=c[S.index([0]*S.r)]*gso_series(l,0,e0).get(e0,0)*np.conj(gso_series(r,0,e0).get(e0,0))
        out.append(complex(np.round(v,6)))
    return out
if __name__=='__main__':
    s=Setup(*FR['5d-111']); Mi,Mj=rmat(s,RI),rmat(s,RJ); n=s.N
    PH={'id':('i','j'),'cyc':('j','k'),'cyc2':('k','i'),'(ij)':('j','i'),'(jk)':('i','k'),'(ik)':('k','j')}
    for t,(k,i,j) in enumerate(s.lifts()):
        if not all(s.levelmatch(x) for x in s.secs(i,j).values()): continue
        b,tors,conn=joint(s,Mi,Mj,(i,j)); Ri=El(s.L,Mi,b[:n]); Rj=El(s.L,Mj,b[n:]); R={'i':Ri,'j':Rj,'k':Ri*Rj}
        res={}
        for nm,(x,y) in PH.items():
            A,B=i*R[x],j*R[y]; assert A*A==B*B and A*(B*A)==B
            v=[vac(s,g) for g in (A,B,A*B)]
            res[nm]=[v[0][0].real,v[0][1].real]+[w[2].real if abs(w[2].imag)<1e-6 else w[2] for w in v]
        print(t,'L',[(x,honest(x)) for x in D_traces(s,i,j,box=1)]); print('   R',[(x,honest(x)) for x in traces_R(s,Ri,Rj)])
        print('   diag (1,-1,i,j,k)',res,flush=True)
