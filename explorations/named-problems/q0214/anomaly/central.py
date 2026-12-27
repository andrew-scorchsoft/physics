"""S3 and the central element c=R_{-1} on the -1 sector, frame 111. For each class: find phases of R with zero mixed class, then compare
the traces of L and R on the 2-dim twist-field space S_p, momentum by momentum."""
import sys
from mixed import *
def S_traces(s,i,j,side,box=1):
    bl2,bl4,br2,br4=([h,-h,z,z],[q,-q,z,z],[F(1),z,z,z],[h,z,z,z]) if side=='L' else ([h,h,z,z],[q,q,z,z],[z]*4,[z]*4)
    S={'-1':Sector(s.L,i*i,bl2,br2,2)}
    for nm,g in (('i',i),('j',j),('k',i*j)): S[nm]=Sector(s.L,g,bl4,br4,4)
    e0=F(-1,2) if side=='L' else F(0)
    I=s.Ibasis(); pts=[[sum((F(x,4)*F(int(sp.Rational(v[a]).p),int(sp.Rational(v[a]).q)) for x,v in zip(t,I)),F(0)) for a in range(s.N)] for t in itertools.product(range(-4*box,4*box+1),repeat=len(I))]
    cols=[]
    for nm,a,b in (('-1',1,0),('-1',1,1),('i',2,1),('j',2,1),('k',2,1)):
        sec=S[nm]; c,l,r=sec.transform(a,b); L0=gso_series(l,0,0).get(F(0),0); rn=gso_series(r,0,e0).get(e0,0)
        X=[s.amb(sec.X,[int(x==k) for x in range(sec.r)]) for k in range(sec.r)]
        QX=[[sum(int(s.Q[u,v])*x[v] for v in range(s.N) if s.Q[u,v]) for u in range(s.N)] for x in X]; col=[]
        for p in pts:
            mm=[sum((pa*w for pa,w in zip(p,qx) if pa and w),F(0)) for qx in QX]
            col.append(c[sec.index([int(x) for x in mm])]*L0*np.conj(rn)/2/(1 if side=='L' or nm=='x' else 1) if all(isint(x) for x in mm) else 0)
        cols.append(col)
    return {tuple(str(x) for x in p):tuple(complex(np.round(c[a],4)) for c in cols) for a,p in enumerate(pts) if abs(cols[0][a])>1e-6}
if __name__=='__main__':
    s=Setup(*FR['5d-111']); Mi,Mj=rmat(s,RI),rmat(s,RJ); n=s.N; only=[int(x) for x in sys.argv[1:]]
    PH={'id':('i','j'),'cyc':('j','k'),'cyc2':('k','i'),'(ij)':('j','i'),'(jk)':('i','k'),'(ik)':('k','j')}
    lifts={t:x for t,x in enumerate(s.lifts())}
    for t in only:
        k,i,j=lifts[t]; b,tors,conn=joint(s,Mi,Mj,(i,j)); found=None; seen=0
        for co in itertools.product((0,1),repeat=len(tors)):
            bb=[(x+sum((co[a]*tors[a][u] for a in range(len(tors))),F(0)))%1 for u,x in enumerate(b)]
            Ri=El(s.L,Mi,bb[:n]); Rj=El(s.L,Mj,bb[n:]); R={'i':Ri,'j':Rj,'k':Ri*Rj}; bits=[]
            for x,y in PH.values():
                v=[vac(s,g)[2].real for g in (i*R[x],j*R[y],i*R[x]*j*R[y])]; bits.append(int(v[0]*v[1]*v[2]<0))
            seen+=1
            if len(set(bits))==1: found=(co,bits,Ri,Rj); break
        r=s.spectrum(i,j); nV=round(5+sum(r[x][1].real for x in ('-1','i','j','k'))/4); nH=round(sum(r[x][0].real for x in ('-1','i','j','k'))/4)
        print('lift',t,'nV',nV,'nH',nH,'mixed class zero for R choice',found and found[:2],'after',seen)
        if not found: continue
        TL,TR=S_traces(s,i,j,'L'),S_traces(s,*found[2:],'R'); f=lambda v:tuple(round(x.real) if abs(x.imag)<1e-6 else x for x in v)
        print('   S_p traces (1,-1,i,j,k): L | R ->',Counter((f(TL.get(p,(0,)*5)),f(TR.get(p,(0,)*5))) for p in set(TL)|set(TR)),flush=True)
