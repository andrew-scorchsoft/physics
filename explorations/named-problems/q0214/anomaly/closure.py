"""S2: exact Q8_R relations among phases commuting with the orbifold; S3: sectors of L_a R_b; plus per-sector counts and the honest-rep test."""
import sys
from rsym import *
sys.path.insert(0,'../orbifold')
from reptest import D_traces, honest
def joint(s,Mi,Mj,gs,relations=True):
    """all (b_i,b_j): commute with gs and satisfy R_i^2=R_j^2, R_i R_j R_i=R_j"""
    n=s.N; L=s.L; I=m(np.eye(n,dtype=int)); O=np.zeros((n,n),dtype=object); z=[0]*n
    rows=[];rhs=[]
    for g in gs:
        for M,first in ((Mi,1),(Mj,0)):
            R0=El(L,M,z); B=g.M.T-I
            rows.append(np.hstack([B,O] if first else [O,B])); rhs+=[q-p for p,q in zip((R0*g).a,(g*R0).a)]
    if relations:
        i=El(L,Mi,z);j=El(L,Mj,z)
        rows.append(np.hstack([I+Mi.T,-(I+Mj.T)])); rhs+=[q-p for p,q in zip((i*i).a,(j*j).a)]
        rows.append(np.hstack([I+(Mj.dot(Mi)).T,Mi.T-I])); rhs+=[q-p for p,q in zip((i*(j*i)).a,j.a)]
    return solvemod1(np.vstack(rows),rhs)
def spin_class(s,g,bl,br,n=4):
    sec=Sector(s.L,g,bl,br,n); c,l,r=sec.transform(1,0); ex=set()
    nz=[sec.q[t]/2 for t in range(sec.Dn) if abs(c[t])>1e-8]
    for a in (0,1):
        for kl in gso_series(l,a,1):
            for b in (0,1):
                for kr in gso_series(r,b,1):
                    for x in nz: ex.add((kl-kr+x)*n%1)
    return [str(x) for x in ex]
q,h,z=F(1,4),F(1,2),F(0)
if __name__=='__main__':
  for nm in sys.argv[1:]:
    s=Setup(*FR[nm]); Mi,Mj=rmat(s,RI),rmat(s,RJ)
    for t,(k,i,j) in enumerate(s.lifts()):
        if not all(s.levelmatch(x) for x in s.secs(i,j).values()): continue
        r=s.spectrum(i,j); cnt={x:'V%.0f H%.0f'%(r[x][1].real/4,r[x][0].real/4) for x in ('-1','i','j','k')}
        J=joint(s,Mi,Mj,(i,j)); hon=all(honest(x) for x in D_traces(s,i,j,box=1))
        print(nm,t,cnt,'-1 sector honest',hon,'| Q8_R closes:',J is not None,end=' ')
        if J:
            b,tors,conn=J; n=s.N; Ri=El(s.L,Mi,b[:n]); Rj=El(s.L,Mj,b[n:])
            assert Ri*Ri==Rj*Rj and Ri*(Rj*Ri)==Rj and all(x*y==y*x for x in (Ri,Rj) for y in (i,j))
            d=i*i*Ri*Ri; assert (d.M==np.eye(n,dtype=int)).all()
            R={'i':Ri,'j':Rj,'k':Ri*Rj}; Lg={'i':i,'j':j,'k':i*j}
            print('torsion',[max(x.denominator for x in v) for v in tors],'conn',len(conn),'c*(-1)_L translation',[str(x) for x in d.a])
            print('    R spin class',{b_:spin_class(s,R[b_],[q,q,z,z],[z]*4) for b_ in 'ijk'},'LR',{a+b_:spin_class(s,Lg[a]*R[b_],[h,z,z,z],[h,z,z,z]) for a in 'ijk' for b_ in 'ijk'},end='')
        print(flush=True)
