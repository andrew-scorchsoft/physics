"""Do the three orthogonal right pi-rotations found for a class-0 n_V=7 lift close to Q8, modulo the orbifold group, exactly?"""
import sys
from search_r import *
def inv(M): return np.rint(np.linalg.inv(M.astype(float))).astype(int).astype(object)
def prod_affine(L,seq,n,nu):
    """phase of a product of elements; each is (M,const,index) with a=const+x_index. Returns (M,const,[coeff matrices])"""
    M=None
    for (N,c,idx) in reversed(seq):       # rightmost first
        co=[np.zeros((n,n),dtype=object) for _ in range(nu)]
        if idx is not None: co[idx]=m(np.eye(n,dtype=int))
        if M is None: M,a,A=N,list(c),co
        else:
            x=(El(L,N,c)*El(L,M,a)).a           # constant part, exact incl. quadratic signs
            A=[A[u]+M.T.dot(co[u]) for u in range(nu)]; M=N.dot(M); a=x
    return M,a,A
def solve_rel(s,rels,nu):
    rows=[];rhs=[]
    for l,r in rels:
        Ml,al,Al=prod_affine(s.L,l,s.N,nu); Mr,ar,Ar=prod_affine(s.L,r,s.N,nu)
        if not (Ml==Mr).all(): return None
        rows.append(np.hstack([x-y for x,y in zip(Al,Ar)])); rhs+=[(q-p)%1 for p,q in zip(al,ar)]
    return solvemod1(np.vstack(rows),rhs)
def attempt(s,i,j,c1,c2):
    n=s.N; G=Group([i,j]).el; z=[F(0)]*n; R1=(c1[4],z,0); R2=(c2[4],z,1); base=[]
    for g in (i,j):
        for R in (R1,R2):
            T=R[0].dot(g.M).dot(inv(R[0])); hh=[x for x in G if (x.M==T).all()]
            if not hh: return []
            base.append(([R,(g.M,g.a,None)],[(hh[0].M,hh[0].a,None),R]))
    if solve_rel(s,base,2) is None: return []
    out=[]
    for a,g in enumerate(G):
        for b,h_ in enumerate(G):
            r=base+[([R1,R1],[(g.M,g.a,None),R2,R2]),([R1,R2,R1],[(h_.M,h_.a,None),R2])]
            x=solve_rel(s,r,2)
            if x: out.append((a,b,x))
    return out
if __name__=='__main__':
    s=Setup(*FR['5d-111p']); nh,C=candidates(s,1); lifts=dict(enumerate(s.lifts()))
    for t in [int(x) for x in sys.argv[1:]]:
        k,i,j=lifts[t]; G=Group([i,j]).el; ok=[c for c in C if normalises(s,c[4],G,(i,j)) is not None]
        for c in ok: print(t,c[0],c[1],'axis signs',c[2],'h_I',c[3].tolist())
        P=[c for c in ok if c[0]=='1']; Q_=[c for c in ok if c[0]!='1']
        for a in P[:4]:
            for b in Q_:
                r=attempt(s,i,j,a,b)
                if r: print('  CLOSES',a[:3],a[3].tolist(),b[:3],b[3].tolist(),'words',[(x[0],x[1]) for x in r],'freedom',[max(y.denominator for y in v) for v in r[0][2][1]],len(r[0][2][2]),flush=True)
    print('I basis',s.Ibasis())
