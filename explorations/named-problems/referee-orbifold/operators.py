# Explicit zero-mode operators on the -1 twisted sector; fixes the order-2 element of H^3(Q8,U(1))=Z8.
from scan import *
ei=lambda x: cmath.exp(2j*pi*float(x))
eps=lambda a,b: (-1)**(int(a.dot(En).dot(b))%2)
Bi=vF(np.array(B.inv().tolist(),dtype=object))
Mm=np.array((Mi*Mi).tolist(),dtype=object)
Nb=kernel_basis(-Mm)                      # basis of N (l with -1 l=-l)
Pn=vF((np.eye(10,dtype=int).astype(object)-Mm))*H; Pk=vF((np.eye(10,dtype=int).astype(object)+Mm))*H
ip=lambda a,b: a.dot(Gf).dot(b)
isint=lambda v: all(F(t).denominator==1 for t in v)
Gam=np.eye(10,dtype=int).astype(object)
# lattice vectors with projections onto K : solve membership by linear algebra over K*/K reps
proj=[Pk.dot(Gam[a]) for a in range(10)]
def lam_with_proj(k):      # some l in Gamma with K-projection k (coeff vector), or None
    # search small combos of basis: solve P l = k through Smith on 2P
    global _S
    try: _S
    except NameError:
        from smith import smith
        _S=smith(np.vectorize(lambda t:int(2*t),otypes=[object])(Pk))
    U,S,V=_S; b=U.dot(2*np.array(k,dtype=object)); y=[]
    for r in range(10):
        if S[r,r]==0:
            if b[r]!=0: return None
            y.append(0)
        else:
            q=F(b[r])/F(int(S[r,r])); 
            if q.denominator!=1: return None
            y.append(int(q))
    l=V.dot(np.array(y,dtype=object)); assert (Pk.dot(l)==k).all(); return l
class Twisted:
    def __init__(s,ai,aj,p0):
        s.g={'i':Lift(Mi,ai),'j':Lift(Mj,aj)}; s.g['k']=s.g['i']*s.g['j']; s.m=s.g['i']*s.g['i']; s.p0=p0
        # two generators of N/2N*
        for a,b in itertools.combinations(range(4),2):
            if int(ip(Nb[:,a],Nb[:,b]))%2: s.n1,s.n2=Nb[:,a],Nb[:,b]; break
        r1=cmath.sqrt(eps(s.n1,s.n1)*s.rad(2*s.n1)); r2=cmath.sqrt(eps(s.n2,s.n2)*s.rad(2*s.n2))
        s.W1=r1*np.array([[0,1],[1,0]],complex); s.W2=r2*np.array([[1,0],[0,-1]],complex)
        s.A={};s.k={}
        for h in 'ij':
            M=s.g[h].M; s.k[h]=M.dot(p0)-p0; assert isint(s.k[h]) ; s.k[h]=np.array([int(t) for t in s.k[h]],dtype=object); s.A[h]=s.solve(h)
        gi=s.g['i']; kj=s.k['j']; s.k['k']=gi.M.dot(kj)+s.k['i']
        s.A['k']=ei(gi.s(kj))*eps(gi.M.dot(kj),s.k['i'])*s.A['i'].dot(s.A['j'])
        for nu in (s.n1,s.n2):   # check k intertwines
            assert np.allclose(s.A['k'].dot(s.W(nu)),ei(s.g['k'].s(nu))*s.W(s.g['k'].M.dot(nu)).dot(s.A['k'])),'k'
    def rad(s,t):              # scalar W_t, t in 2N*, t=-2n with l=n+k in Gamma
        n=-t*H
        # need l in Gamma with N-projection n
        for co in itertools.product((0,1),repeat=4):
            for kk in s.kreps():
                l=n+kk
                if isint(l):
                    l=np.array([int(x) for x in l],dtype=object)
                    return eps(l,t)*ei(-s.m.s(l))*ei(ip(kk,s.p0)-ip(n,n)/2)
        raise ValueError
    _kr=None
    def kreps(s):
        if Twisted._kr is None:
            V,Gk,Gi=kdata(s.m); r=[]
            for c in itertools.product(range(2),repeat=6):
                v=V.dot(Gi.dot(np.array(c,dtype=object))); 
                r.append(v)
            Twisted._kr=r
        return Twisted._kr
    def W(s,nu):
        nu=np.array([int(x) for x in nu],dtype=object)
        for a in (0,1):
            for b in (0,1):
                t=nu-a*s.n1-b*s.n2
                if all(int(ip(t,Nb[:,c]))%2==0 for c in range(4)):
                    # W_{n1}^a W_{n2}^b W_t = phases * W_nu
                    X=np.eye(2,dtype=complex); cur=np.zeros(10,dtype=int).astype(object)
                    for f,v,Y in ((a,s.n1,s.W1),(b,s.n2,s.W2)):
                        if f: X=X.dot(Y)*eps(cur,v); cur=cur+v
                    return X*s.rad(t)*eps(cur,t)
    def selfcheck(s,n=60):
        rng=np.random.default_rng(1)
        for _ in range(n):
            a=Nb.dot(rng.integers(-3,4,4).astype(object)); b=Nb.dot(rng.integers(-3,4,4).astype(object))
            assert np.allclose(s.W(a).dot(s.W(b)),eps(a,b)*s.W(a+b))
            for h in 'ijk': assert np.allclose(s.A[h].dot(s.W(a)),ei(s.g[h].s(a))*s.W(s.g[h].M.dot(a)).dot(s.A[h]))
    def solve(s,h):
        g=s.g[h]; rows=[]
        for nu in (s.n1,s.n2):
            P=s.W(nu); Q=ei(g.s(nu))*s.W(g.M.dot(nu))   # A P = Q A
            rows.append(np.kron(np.eye(2),P.T)-np.kron(Q,np.eye(2)))
        U,S,Vh=np.linalg.svd(np.vstack(rows)); assert S[-1]<1e-9 and S[-2]>1e-6
        A=Vh[-1].conj().reshape(2,2); return A/cmath.sqrt(np.linalg.det(A))
    def op(s,h,p1):           # matrix of R_h on |p1> tensor T, p1 fixed by h
        g=s.g[h]; l=lam_with_proj(p1-s.p0); assert l is not None
        nu=g.M.dot(l)+s.k[h]-l; assert all(x==0 for x in Pk.dot(nu))
        return ei(g.s(l))*eps(g.M.dot(l),s.k[h])*eps(l,nu)*s.W(nu).dot(s.A[h])
def canon(g,p): return complex(gauss(g,[Bf.dot(p)])[0]*OC*FERM)
def run(ai,aj,verbose=True):
    gi=Lift(Mi,ai); m=gi*gi
    zero=np.array([F(0)]*10,dtype=object); x0=Bi.dot(X['i'])
    p0=zero if incoset(m,zero) else x0
    T=Twisted(ai,aj,p0); T.selfcheck()
    V,Gk,Gi,v=sector(m); res={}
    for h in 'ijk':
        # fixed momenta p1 in p0+K* , invariant under h
        Vh,Gh,Ghi=kdata(T.g[h]); cs=[]
        # candidates: p1=c in (span fixed) with p1-p0 in K*;  scan 1/4-integer combos of K_h basis
        for c in itertools.product([F(a,4) for a in range(-3,5)],repeat=4):
            p1=Vh.dot(np.array(c,dtype=object))
            if incoset(m,Bf.dot(p1)): cs.append(p1)
        ph=[]; dims=0
        rng=np.random.default_rng(0); idx=rng.permutation(len(cs))[:24]
        pl=[cs[a] for a in idx]; can=gauss(T.g[h],[Bf.dot(p) for p in pl])
        for p,cn in zip(pl,can):
            tr=np.trace(T.op(h,p)); cn=cn*OC*FERM
            assert abs(abs(tr)-abs(cn))<1e-6,(h,tr,cn)
            if abs(tr)>1e-6: ph.append(cn/tr)
        assert ph and np.allclose(ph,ph[0]),(h,ph)
        res[h]=ph[0]; 
    sign=res['i']*res['j']/res['k']
    return T,res,sign
if __name__=='__main__':
    L_=[(str(n),x[:10],x[10:]) for n,x in enumerate(sols)]+[('file%d'%n,*q) for n,q in enumerate(ph_files())]
    for n,ai,aj in L_:
        a=analyse(ai,aj)
        if not all(a['LM'].values()): continue
        T,res,sg=run(ai,aj)
        print(n,'coset has 0:',a['m0'],'canonical phases consistent on all sampled momenta; rho(i)rho(j)/rho(k)=',np.round(sg,6))
