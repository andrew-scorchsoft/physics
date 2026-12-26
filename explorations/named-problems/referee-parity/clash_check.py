"""Does the right-multiplication Q8' (inside SU(2)_R) survive in the odd-n_V Q8 orbifolds of q0214/orbifold?
For each lift (i,j) of the orbifold group, look for lifts i',j' of right multiplication by unit quaternions on the left D4
that commute exactly with i and j and close to Q8.  Unknown: characters of Gamma in U(1).
Usage: python3 clash_check.py <folder holding the orbifold scripts>"""
import sys; sys.path.insert(0,sys.argv[1])
from test_frames import *
from collections import Counter
RI=[[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]]; RJ=[[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0]]
def rmat(s,Lm):
    D=sp.eye(s.N); D[2*s.r:2*s.r+4,2*s.r:2*s.r+4]=sp.Matrix(Lm); M=s.Pi*D*s.P
    assert all(x.q==1 for x in M); M=np.array([[int(M[a,b]) for b in range(s.N)] for a in range(s.N)],dtype=object)
    assert (M.T.dot(s.L.G).dot(M)==s.L.G).all(); return M
def solve(s,i,j,closure=True):
    n=s.N; Mi,Mj=rmat(s,RI),rmat(s,RJ)
    def rel(x):
        a,b=El(s.L,Mi,x[:n]),El(s.L,Mj,x[n:]); out=[]
        prs=[(a*i,i*a),(a*j,j*a),(b*i,i*b),(b*j,j*b)]
        if closure: prs+=[(a*a,b*b),(a*(b*a),b)]
        for u,v in prs:
            assert (u.M==v.M).all(); out+=[p-q for p,q in zip(u.a,v.a)]
        return out
    # rel is affine in x over R/Z: build A by evaluating on a fine character, exact because coefficients are small integers
    c=rel([F(0)]*(2*n)); K=10007; A=[]
    for t in range(2*n):
        x=[F(0)]*(2*n); x[t]=F(1,K); d=[(p-q)%1 for p,q in zip(rel(x),c)]
        col=[]
        for y in d:
            z=y*K; assert z.denominator==1; z=int(z); col.append(z if z<K/2 else z-K)
        A.append(col)
    A=np.array(A,dtype=object).T; U,D,V=snf(A); m=A.shape[0]
    rhs=[-sum((U[r,k]*c[k] for k in range(m)),F(0)) for r in range(m)]
    y=[]
    for r in range(m):
        d=D[r,r] if r<2*n else 0
        if d==0:
            if not isint(rhs[r]): return None
            if r<2*n: y.append(F(0))
        else: y.append(rhs[r]/int(d))
    x=[sum((V[r,t]*y[t] for t in range(2*n)),F(0)) for r in range(2*n)]
    assert all(isint(z) for z in rel(x)); return El(s.L,Mi,x[:n]),El(s.L,Mj,x[n:])
if __name__=='__main__':
    for nm in ('5d-111p','5d-111'):
        s=Setup(*FR[nm]); cnt=Counter()
        for b,(k,i,j) in enumerate(s.lifts()):
            r=s.spectrum(i,j)
            if not all(r['lm'].values()): continue
            nv=5+sum(round(r[x][1].real/4) for x in ('-1','i','j','k')); nh=sum(round(r[x][0].real/4) for x in ('-1','i','j','k'))
            cnt[(nv,nh,'commuting lifts exist' if solve(s,i,j,False) else 'no commuting lift',"Q8' closes" if solve(s,i,j) else "Q8' does not close")]+=1
        print(nm); [print('   n_V=%d n_H=%d : %s; %s  x%d'%(*k,v)) for k,v in sorted(cnt.items())]
