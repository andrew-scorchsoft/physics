# c on the massless hyper scalars of the -1 sector, by explicit zero-mode operators on |p> x T for all light p at the locus.
from symm import *
ei=lambda x: cmath.exp(2j*pi*float(x)); eps=lambda a,b:(-1)**(int(a.dot(En).dot(b))%2); ipG=lambda a,b:a.dot(Gf).dot(b)
Mm=np.array((Mi*Mi).tolist(),dtype=object); Nb=kernel_basis(-Mm); H_=F(1,2); Id=np.eye(10,dtype=int).astype(object)
Pn=vF(Id-Mm)*H_; Pk=vF(Id+Mm)*H_; toI=lambda v:np.array([int(x) for x in v],dtype=object); isint=lambda v:all(F(t).denominator==1 for t in v)
_S=smith(np.vectorize(lambda t:int(2*t),otypes=[object])(Pk))
def lamK(k):     # l in Gamma with K-projection k (lattice coordinates)
    U,S,V=_S; b=U.dot(2*np.array(k,dtype=object)); y=[]
    for r in range(10):
        if S[r,r]==0: assert b[r]==0; y.append(0)
        else: q=F(b[r])/int(S[r,r]); assert q.denominator==1; y.append(int(q))
    l=V.dot(np.array(y,dtype=object)); assert (Pk.dot(l)==k).all(); return l
_aux={}
def auxp(m,g,h):   # a few momenta of the -1 coset fixed by g with non-zero canonical trace: they fix the phase of g
    k=(str(g.a),h)
    if k not in _aux:
        V,Gk,Gi=kdata(g); o=[]
        for c in itertools.product([F(a,4) for a in range(-2,3)],repeat=V.shape[1]):
            p=Bf.dot(V.dot(np.array(c,dtype=object)))
            if incoset(m,p) and abs(trace((str(g.a),h),g,p))>1e-6: o.append(p)
            if len(o)>=4: break
        assert o; _aux[k]=o
    return _aux[k]
class Sector:
    """|p> x T, p in ps (ambient, all in K*+v).  U_a U_b=eps(a,b)U_{a+b};  U_{theta l}=e(-s_m(l)+l_K.p-l_N^2/2)U_l on |p>.  basis |p>t:=U_{d_p}|p0>t"""
    def __init__(s,m,ps):
        s.m=m; s.p=[Binv.dot(p) for p in ps]; s.p0=s.p[0]; s.d=[lamK(p-s.p0) for p in s.p]; s.d[0]=0*s.d[0]
        for a,b in itertools.combinations(range(4),2):
            if int(ipG(Nb[:,a],Nb[:,b]))%2: s.n1,s.n2=Nb[:,a],Nb[:,b]; break
        r1=cmath.sqrt(eps(s.n1,s.n1)*s.rad(2*s.n1)); r2=cmath.sqrt(eps(s.n2,s.n2)*s.rad(2*s.n2))
        s.W1=r1*np.array([[0,1],[1,0]],complex); s.W2=r2*np.array([[1,0],[0,-1]],complex)
        rng=np.random.default_rng(2)
        for _ in range(40):
            a=Nb.dot(rng.integers(-3,4,4).astype(object)); b=Nb.dot(rng.integers(-3,4,4).astype(object)); assert np.allclose(s.W(a)@s.W(b),eps(a,b)*s.W(a+b))
    def rad(s,t):    # scalar U_t on |p0>, t=theta l - l
        n=-t*H_; V,Gk,Gi=kdata(s.m)
        for c in itertools.product(range(2),repeat=6):
            kk=V.dot(Gi.dot(np.array(c,dtype=object))); l=n+kk
            if isint(l): l=toI(l); return eps(l,t)*ei(-s.m.s(l)+ipG(kk,s.p0)-ipG(n,n)/2)
        raise ValueError
    def W(s,nu):
        nu=toI(nu)
        for a in (0,1):
            for b in (0,1):
                t=nu-a*s.n1-b*s.n2
                if all(int(ipG(t,Nb[:,c]))%2==0 for c in range(4)):
                    X_=np.eye(2,dtype=complex); cur=0*s.n1
                    for f,v,Y in ((a,s.n1,s.W1),(b,s.n2,s.W2)):
                        if f: X_=X_@Y*eps(cur,v); cur=cur+v
                    return X_*s.rad(t)*eps(cur,t)
        raise ValueError
    def op(s,R):     # matrix of a lattice automorphism with phases, up to one overall scalar
        e=lamK(R.M.dot(s.p0)-s.p0); rows=[]
        for nu in (s.n1,s.n2):
            Q=ei(R.s(nu))*(-1)**(int(ipG(R.M.dot(nu),e))%2)*s.W(R.M.dot(nu)); rows.append(np.kron(np.eye(2),s.W(nu).T)-np.kron(Q,np.eye(2)))
        U,S,Vh=np.linalg.svd(np.vstack(rows)); assert S[-1]<1e-9<1e-6<S[-2]; A=Vh[-1].conj().reshape(2,2); A=A/cmath.sqrt(np.linalg.det(A))
        n=len(s.p); T=np.zeros((2*n,2*n),complex)
        for a in range(n):
            q=R.M.dot(s.p[a]); b=[c for c in range(n) if (s.p[c]==q).all()]; assert len(b)==1,'locus not symmetric'; b=b[0]
            Md=R.M.dot(s.d[a]); nu=toI(Md+e-s.d[b]); assert all(x==0 for x in Pk.dot(nu))
            T[2*b:2*b+2,2*a:2*a+2]=ei(R.s(s.d[a]))*eps(Md,e)*eps(s.d[b],nu)*s.W(nu)@A
        return T
    def physical(s,gi,gj,ps):
        """projector on Q8-invariant states (left scalars and right O vacuum are Q8 singlets up to a phase, fixed by the canonical trace)"""
        Os=[]; chk=0; n0=2*len(ps)
        for h,g in (('i',gi),('j',gj)):
            aux=auxp(s.m,g,h); S2=Sector(s.m,list(ps)+aux); Tb=S2.op(g); T=Tb[:n0,:n0]; sc=None      # same basis on ps
            for a,p in enumerate(list(ps)+aux):
                if (g.M.dot(S2.p[a])==S2.p[a]).all():
                    c=trace((str(g.a),h),g,p); t=np.trace(Tb[2*a:2*a+2,2*a:2*a+2])
                    if abs(t)>1e-9: 
                        if sc is None: sc=c/t
                        assert abs(c-sc*t)<1e-6; chk+=1
                    else: assert abs(c)<1e-6
            assert sc is not None; T=T*sc; assert np.allclose(T@T,np.eye(len(T))); Os.append(T)
        A,C=Os; assert np.allclose(A@C,C@A); I_=np.eye(len(A)); return (I_+A)@(I_+C)/4,chk
    def span(s,Pr):
        U,S,V=np.linalg.svd(Pr); r=int(round(np.trace(Pr).real)); return U[:,:r]
