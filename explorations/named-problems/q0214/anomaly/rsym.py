"""Does right multiplication Q8 on D4_L commute with each orbifold lift, and what does it close to?"""
import sys; sys.path.insert(0,'../orbifold')
sys.dont_write_bytecode=True
from test_frames import *
RI=[[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]]
RJ=[[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0]]
m=lambda x:np.array(x,dtype=object); I4=m(np.eye(4,dtype=int))
for A in (RI,RJ):
    for B in (QI,QJ): assert (m(A).dot(m(B))==m(B).dot(m(A))).all()
    assert (m(A).dot(m(A))==-I4).all()
assert (m(RI).dot(m(RJ))==-m(RJ).dot(m(RI))).all()
def rmat(s,Lm):
    D=sp.eye(s.N); D[2*s.r:2*s.r+4,2*s.r:2*s.r+4]=sp.Matrix(Lm); M=s.Pi*D*s.P
    assert all(x.q==1 for x in M); return m([[int(M[a,b]) for b in range(s.N)] for a in range(s.N)])
def solvemod1(A,rhs):
    """A x = rhs mod 1; returns a particular solution, generators of torsion freedom, basis of connected freedom, or None"""
    U,D,V=snf(A); mm,n=A.shape
    r=[sum((U[a,k]*rhs[k] for k in range(mm)),F(0)) for a in range(mm)]
    y=[F(0)]*n; tors=[]; conn=[]
    for a in range(max(mm,n)):
        d=D[a,a] if a<min(mm,n) else 0
        if d==0:
            if a<mm and not isint(r[a]): return None
            if a<n: conn.append([V[t,a] for t in range(n)])
        else:
            y[a]=r[a]/int(d)
            if abs(d)>1: tors.append([F(int(V[t,a]),int(d))%1 for t in range(n)])
    return [sum((V[t,k]*y[k] for k in range(n)),F(0))%1 for t in range(n)],tors,conn
def commuting(s,M,gs):
    """phases b with El(M,b) commuting exactly with every g"""
    L=s.L;n=s.N;I=m(np.eye(n,dtype=int)); rows=[];rhs=[]
    for g in gs:
        assert (M.dot(g.M)==g.M.dot(M)).all()
        R0=El(L,M,[0]*n); x=(R0*g).a; y=(g*R0).a      # a(Rg)=a_g+M_g^T b ; a(gR)=b+M_R^T a_g
        rows.append(g.M.T-I); rhs+=[q-p for p,q in zip(x,y)]
    return solvemod1(np.vstack(rows),rhs)
if __name__=='__main__':
    for nm in ('5d-111','5d-111p','5d-222a'):
        s=Setup(*FR[nm]); Mi,Mj=rmat(s,RI),rmat(s,RJ)
        for t,(k,i,j) in enumerate(s.lifts()):
            if not all(s.levelmatch(x) for x in s.secs(i,j).values()): continue
            r=s.spectrum(i,j); H=sum(r[x][0].real for x in ('-1','i','j','k'))/4; V=5+sum(r[x][1].real for x in ('-1','i','j','k'))/4
            a,b=commuting(s,Mi,(i,j)),commuting(s,Mj,(i,j))
            print(nm,t,'nV %.0f nH %.0f'%(V,H),'R_i',a is not None,'R_j',b is not None,'torsion freedom',a and [max(x.denominator for x in q) for q in a[1]],'connected',a and len(a[2]),flush=True)
