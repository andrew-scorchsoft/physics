"""Q8 orbifolds: left D4 rotated by unit quaternions, right movers by Z2xZ2 on three axes m1,m2,m3 of K=U^r+D4(-1)."""
import sys, itertools, random
from orb import *
from fractions import Fraction as F

# Gamma^{4+r,4+r} = U^r + (D4_L + D4_R(-1) glued).  Ambient coordinates: (u1,w1,..;l1..l4;r1..r4)
def ambient(r):
    N=2*r+8; Q=np.zeros((N,N),dtype=object)
    for i in range(r): Q[2*i,2*i+1]=Q[2*i+1,2*i]=1
    for i in range(4): Q[2*r+i,2*r+i]=1; Q[2*r+4+i,2*r+4+i]=-1
    D4=[[1,1,0,0],[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]]
    h=F(1,2); V=[]
    for i in range(2*r): V.append([int(i==j) for j in range(N)])
    for v in D4: V.append([0]*(2*r)+v+[0]*4)
    # glue vectors + D4_R : diag v, diag s and D4_R, reduce to a basis
    gens=[[0]*(2*r)+v+[0]*4 for v in D4]+[[0]*(2*r+4)+v for v in D4]+[[0]*(2*r)+[1,0,0,0]*2,[0]*(2*r)+[h]*8]
    A=np.array([[int(2*x) for x in g] for g in gens],dtype=object).T
    U,D,Vv=snf(A); k=sum(1 for i in range(min(D.shape)) if D[i,i])
    Ui=np.rint(np.linalg.inv(U.astype(float))).astype(int).astype(object)
    B=Ui.dot(D)[:,:k]
    cols=[[F(int(i==j)) for j in range(N)] for i in range(2*r)]+[[F(int(B[i,j]),2) for i in range(N)] for j in range(k)]
    P=sp.Matrix([[sp.Rational(c[i].numerator,c[i].denominator) for c in cols] for i in range(N)])
    G=(P.T*sp.Matrix(Q.tolist())*P)
    G=np.array([[int(G[i,j]) for j in range(N)] for i in range(N)],dtype=object)
    assert abs(sp.Matrix(G.tolist()).det())==1 and all(G[i,i]%2==0 for i in range(N))
    return N,Q,P,G
QI=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
QJ=[[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]
def refl(N,Q,ms):
    R=sp.eye(N)
    for m in ms:
        m=sp.Matrix(m); n=(m.T*sp.Matrix(Q.tolist())*m)[0]
        R=(sp.eye(N)-2*m*(m.T*sp.Matrix(Q.tolist()))/n)*R
    return R
class Setup:
    def __init__(s,r,axes):
        """axes: three orthogonal negative vectors in K (ambient coords, length 2r+4: U-part then right part)"""
        s.r=r; s.N,s.Q,s.P,G=ambient(r); s.L=Lat(G); N=s.N
        s.ax=[list(a[:2*r])+[0]*4+list(a[2*r:]) for a in axes]
        Pi=s.P.inv(); s.Pi=Pi
        def mk(Lm,ms):
            R=refl(N,s.Q,ms); D=sp.eye(N); D[2*r:2*r+4,2*r:2*r+4]=sp.Matrix(Lm)
            M=Pi*R*D*s.P
            assert all(x.q==1 for x in M), "not a lattice symmetry"
            M=np.array([[int(M[i,j]) for j in range(N)] for i in range(N)],dtype=object)
            assert (M.T.dot(G).dot(M)==G).all(); return M
        s.Mi=mk(QI,[s.ax[1],s.ax[2]]); s.Mj=mk(QJ,[s.ax[0],s.ax[2]])
        s.solve()
    def solve(s):
        """all phases (a_i,a_j) with i^2=j^2, iji=j exactly; unknown linear parts"""
        n=s.N; L=s.L
        def rel(ai,aj):
            i=El(L,s.Mi,ai); j=El(L,s.Mj,aj)
            x=i*i; y=j*j; z=i*(j*i); assert (x.M==y.M).all() and (z.M==j.M).all()
            return [p-q for p,q in zip(x.a,y.a)]+[p-q for p,q in zip(z.a,j.a)]
        c=rel([0]*n,[0]*n); I=np.array([[int(a==b) for b in range(n)] for a in range(n)],dtype=object)
        # linear parts: a(gh)=a_h + M_h^T a_g
        Ai=np.vstack([I+s.Mi.T, I+(s.Mj.dot(s.Mi)).T])
        # iji: a = a_{ji} + (M_ji)^T a_i ; a_{ji}=a_i+M_i^T a_j
        Aj=np.vstack([-(I+s.Mj.T), s.Mi.T-I])
        A=np.hstack([Ai,Aj]); U,D,V=snf(A)
        rhs=[-sum((U[i,k]*c[k] for k in range(2*n)),F(0)) for i in range(2*n)]
        s.d=[D[i,i] for i in range(2*n)]; s.y0=[]
        for i in range(2*n):
            if s.d[i]==0: assert isint(rhs[i]),"phase obstruction: Q8 does not lift"; s.y0.append(F(0))
            else: s.y0.append(rhs[i]/int(s.d[i]))
        s.V=V; s.rel=rel
    def lifts(s):
        rng=[range(abs(int(d))) if d!=0 else range(1) for d in s.d]
        for k in itertools.product(*rng):
            y=[a+(F(b,int(d)) if d else 0) for a,b,d in zip(s.y0,k,s.d)]
            a=[sum((s.V[i,t]*y[t] for t in range(2*s.N)),F(0)) for i in range(2*s.N)]
            i=El(s.L,s.Mi,a[:s.N]); j=El(s.L,s.Mj,a[s.N:])
            assert i*i==j*j and i*(j*i)==j
            yield k,i,j
    # ---- spectrum
    def amb(s,X,x):
        """ambient vector of X x"""
        n=s.N; v=[sum((s_*y for s_,y in zip(row,x)),F(0)) for row in X]
        return [sum((F(int(s.P[i,k].p),int(s.P[i,k].q))*v[k] for k in range(n)),F(0)) for i in range(n)]
    def light(s,sec,c,axes):
        """momenta of the sector inside span(axes) (p_L=0,p_I=0 : neutral under everything that survives at a
        generic modulus) with norm <=1 and non-zero coefficient"""
        # p = X gi m ; p.X_col = m. p=sum t_a ax_a : m_k = sum t_a (ax_a . X_k) must be integral
        ax=[s.ax[a] for a in axes]; Q=s.Q
        XA=[s.amb(sec.X,[int(i==k) for i in range(sec.r)]) for k in range(sec.r)]
        ip=lambda u,v:sum((F(u[i])*Q[i,j]*v[j] for i in range(s.N) for j in range(s.N) if Q[i,j]),F(0))
        nrm=[-ip(a,a) for a in ax]
        J=[[ip(a,x) for x in XA] for a in ax]
        # t_a runs over multiples of 1/(8) with norm<=1
        out=[]
        rng=[[F(k,8) for k in range(-16,17) if F(k,8)**2*n<=1] for n in nrm]
        for t in itertools.product(*rng):
            n=sum(x*x*y for x,y in zip(t,nrm))
            if n>1: continue
            m=[sum((t[a]*J[a][k] for a in range(len(ax))),F(0)) for k in range(sec.r)]
            if all(isint(x) for x in m):
                z=c[sec.index([int(x) for x in m])]
                if abs(z)>1e-8: out.append((t,n,z))
        return out
    def secs(s,i,j):
        q,h=F(1,4),F(1,2); z=F(0)
        k=i*j; m1=i*i
        S={'-1':Sector(s.L,m1,[h,-h,z,z],[F(1),z,z,z],2)}
        for nm,g in (('i',i),('j',j),('k',k)): S[nm]=Sector(s.L,g,[q,-q,z,z],[h,z,z,z],4)
        return S
    def count(s,sec,a,b,axes):
        """(NS-NS, NS-R) numbers of states: massless, neutral, in space-sector f^a traced with f^b"""
        c,l,r=sec.transform(a,b)
        L0=gso_series(l,0,0).get(F(0),0)
        # left lowest power must be >=0 in NS
        rn=gso_series(r,0,0); rr=gso_series(r,1,0)
        A=B=0
        for t,n,z in s.light(sec,c,axes):
            h=-sp.Rational(n)/2; h=F(int(h.p),int(h.q))  # a sympy key never matches a Fraction key, so this used to drop states
            A+=z*L0*np.conj(rn.get(h,0)); B+=z*L0*np.conj(rr.get(h,0))
        return A,B
    def levelmatch(s,sec):
        """the pair (f, f^n) must equal (f,1): T^n acts trivially on Z[f,1]"""
        c,l,r=sec.transform(1,0); n=sec.n
        ex=set()
        nz=[sec.q[t]/2 for t in range(sec.Dn) if abs(c[t])>1e-8]
        for typL in (0,1):
            for kl in gso_series(l,typL,1):
                for typR in (0,1):
                    for kr in gso_series(r,typR,1):
                        for x in nz: ex.add((kl-kr+x)*n%1)
        return ex=={F(0)}
    def spectrum(s,i,j):
        S=s.secs(i,j); lm={k:s.levelmatch(v) for k,v in S.items()}
        res={'lm':lm}
        if not all(lm.values()): return res
        # untwisted, projected
        # -1 sector, centraliser Q8
        tot=np.zeros(2,complex)
        for b in (0,1): tot+=np.array(s.count(S['-1'],1,b,[0,1,2]))
        for x,axs in (('i',[0]),('j',[1]),('k',[2])):
            # trace of i in the -1 sector only sees p fixed by i
            for b in (1,3): tot+=np.array(s.count(S[x],2,b,axs))
        res['-1']=tot/8
        for x,axs in (('i',[0]),('j',[1]),('k',[2])):
            t=np.zeros(2,complex)
            for b in range(4): t+=np.array(s.count(S[x],1,b,axs))
            res[x]=t/4
        return res
if __name__=='__main__':
    H=sp.Rational(1,2)
    A={'5d-111':(1,[[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0]]),
       '5d-222a':(1,[[0,0,1,1,0,0],[0,0,1,-1,0,0],[1,-1,0,0,0,0]]),
       '5d-222b':(1,[[0,0,1,1,0,0],[0,0,1,-1,0,0],[0,0,0,0,1,1]]),
       '5d-111p':(1,[[H,-H,H,H,0,0],[-H,H,H,H,0,0],[H,H,H,-H,1,0]]),
       '4d-222':(2,[[0,0,0,0,1,1,0,0],[1,-1,0,0,0,0,0,0],[0,0,1,-1,0,0,0,0]]),
       '4d-111':(2,[[0,0,0,0,1,0,0,0],[0,0,0,0,0,1,0,0],[0,0,0,0,0,0,1,0]])}
    from collections import Counter
    for nm in (sys.argv[1:] or A):
        s=Setup(*A[nm]); print(nm,'torsion of lifts',[d for d in s.d if abs(d)!=1 and d!=0],flush=True)
        cnt=Counter()
        for k,i,j in s.lifts():
            r=s.spectrum(i,j)
            if not all(r['lm'].values()): cnt['fail '+str(r['lm'])]+=1; continue
            f=lambda z:'%.3f/%.3f'%(z[0].real/2,z[1].real/4)+('' if abs(z.imag).max()<1e-6 else '!!')
            cnt[' '.join(x+' hh/V='+f(r[x]) for x in ('-1','i','j','k'))]+=1
        for k,v in sorted(cnt.items(),key=lambda x:-x[1]): print('  ',v,k)
