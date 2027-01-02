"""Own engine: 6D (1,0) gauge theory reduced to a point, gauge group U(k), hypers in a rep.
Fields take values in (Grassmann algebra on n generators) x matrices, arithmetic mod p or complex.
Conventions (upper A for chi,mu; lower A for lambda,gamma; a=0,1 lower SU(2)_R; eps^{01}=eps_{01}=1):
 s w_a = g_aA mu^A            s wb_a = g_aA mub^A
 s mu^A = e^{ab} g_aC chi^{AC} w_b      s mub^A = - e^{ab} g_aC wb_b chi^{AC}
 s chi^{AC} = e^{ACEG} e^{ab} g_aE la_bG
 s la_bG = D_bc e^{cd} g_dG + k4 g_bH e_{GBCD}[chi^{HB},chi^{CD}]
 s D_ab = k5 (g_aA [chi^{AC},la_bC} + a<->b)
For anticommuting parameters g -> theta (left-most), s becomes the even derivation theta.Q."""
import numpy as np, itertools
from functools import lru_cache
P=1000003
ep=np.array([[0,1],[-1,0]])
def sgn(t):
    s=1
    for i in range(len(t)):
        for j in range(i+1,len(t)):
            if t[i]==t[j]: return 0
            if t[i]>t[j]: s=-s
    return s
E4=[(p,sgn(p)) for p in itertools.permutations(range(4))]
@lru_cache(None)
def table(n):
    I=[];J=[];K=[];S=[]
    for i in range(1<<n):
        for j in range(1<<n):
            if i&j: continue
            s=0;a=i>>1
            while a: s+=bin(a&j).count('1'); a>>=1
            I.append(i);J.append(j);K.append(i|j);S.append(-1 if s&1 else 1)
    return np.array(I),np.array(J),np.array(K),np.array(S)
class Alg:
    def __init__(s,n,mod=True):
        s.n=n;s.mod=mod;s.dt=np.int64 if mod else complex;s.t=table(n)
    def red(s,x): return x%P if s.mod else x
    def zero(s,r,c): return np.zeros((1<<s.n,r,c),dtype=s.dt)
    def const(s,m):
        m=np.atleast_2d(np.asarray(m,dtype=s.dt)); z=s.zero(*m.shape); z[0]=m; return s.red(z)
    def gen(s,i,m):
        m=np.atleast_2d(np.asarray(m,dtype=s.dt)); z=s.zero(*m.shape); z[1<<i]=m; return s.red(z)
    def mul(s,x,y):
        nx=[i for i in range(1<<s.n) if x[i].any()]; ny=[i for i in range(1<<s.n) if y[i].any()]
        r=s.zero(x.shape[1],y.shape[2])
        for i in nx:
            for j in ny:
                if i&j: continue
                q=0;a=i>>1
                while a: q+=bin(a&j).count('1'); a>>=1
                m=s.red(x[i]@y[j]); r[i|j]+= -m if q&1 else m
        return s.red(r)
def rep(M,k,adj):
    """k x k matrix valued -> rep on C^k (+) gl(k); acts on columns"""
    N=k+(k*k if adj else 0); n=M.shape[0]; R=np.zeros((n,N,N),dtype=M.dtype)
    R[:,:k,:k]=M
    if adj:
        I=np.eye(k,dtype=M.dtype)
        R[:,k:,k:]=np.einsum('nij,kl->nikjl',M,I).reshape(n,k*k,k*k)-np.einsum('ij,nlk->nikjl',I,M).reshape(n,k*k,k*k)
    return R
class Model:
    def __init__(s,k,alg,adj=True,k4=0,k5=0):
        s.k=k;s.G=alg;s.adj=adj;s.k4=k4;s.k5=k5;s.N=k+(k*k if adj else 0)
    def chi(s,f,A,C):
        if A==C: return s.G.zero(s.k,s.k)
        return f['X',A,C] if A<C else s.G.red(-f['X',C,A])
    def D(s,f,a,b): return f['D',min(a,b),max(a,b)]
    def names(s):
        return [('w',a) for a in(0,1)]+[('wb',a) for a in(0,1)]+[('X',A,C) for A in range(4) for C in range(A+1,4)]+\
          [('D',0,0),('D',0,1),('D',1,1)]+[('mu',A) for A in range(4)]+[('mub',A) for A in range(4)]+[('la',a,A) for a in(0,1) for A in range(4)]
    def shape(s,n):
        return {'w':(s.N,1),'wb':(1,s.N),'mu':(s.N,1),'mub':(1,s.N)}.get(n[0],(s.k,s.k))
    def s(s,f,g,only=None):
        """g[a][A]: 1x1 Grassmann numbers (parameters, left-most)"""
        G=s.G; out={}
        def sc(c,M):  # scalar(1x1)*matrix
            r=G.zero(M.shape[1],M.shape[2])
            for i in range(1<<G.n):
                v=c[i,0,0]
                if v:
                    for j in range(1<<G.n):
                        if i&j or not M[j].any(): continue
                        q=0;a=i>>1
                        while a: q+=bin(a&j).count('1'); a>>=1
                        m=G.red(v*M[j]); r[i|j]+= -m if q&1 else m
            return G.red(r)
        Z=lambda n: G.zero(*s.shape(n))
        for a in (0,1):
            x=Z(('w',a));y=Z(('wb',a))
            for A in range(4):
                if g[a][A].any(): x=x+sc(g[a][A],f['mu',A]); y=y+sc(g[a][A],f['mub',A])
            out['w',a]=G.red(x);out['wb',a]=G.red(y)
        R={(A,C):rep(s.chi(f,A,C),s.k,s.adj) for A in range(4) for C in range(4) if A!=C}
        for A in range(4):
            x=Z(('mu',A));y=Z(('mub',A))
            for a in (0,1):
                b=1-a
                for C in range(4):
                    if C!=A and g[a][C].any():
                        x=x+ep[a][b]*sc(g[a][C],G.mul(R[A,C],f['w',b]))
                        y=y-ep[a][b]*sc(g[a][C],G.mul(f['wb',b],R[A,C]))
            out['mu',A]=G.red(x);out['mub',A]=G.red(y)
        for n in s.names():
            if n[0]=='X': out[n]=Z(n)
        for (A,C,E,Q),sg in E4:
            if A<C:
                for a in (0,1):
                    if g[a][E].any(): out['X',A,C]=out['X',A,C]+sg*ep[a][1-a]*sc(g[a][E],f['la',1-a,Q])
        for n in out: out[n]=G.red(out[n])
        # commutator F_Q^H ~ e_{QBCD}[chi^{HB},chi^{CD}]
        cm={}
        if s.k>1:
            for (Q,B,C,D_),sg in E4:
                if C<D_:
                    for H in range(4):
                        if H==B: continue
                        a_=s.chi(f,H,B);b_=f['X',C,D_]
                        cm[Q,H]=G.red(cm.get((Q,H),0)+2*sg*(G.mul(a_,b_)-G.mul(b_,a_)))
        for b in (0,1):
            for Q in range(4):
                x=Z(('la',b,Q))
                for c in (0,1):
                    d=1-c
                    if g[d][Q].any(): x=x+ep[c][d]*sc(g[d][Q],s.D(f,b,c))
                if s.k>1:
                    for H in range(4):
                        if g[b][H].any(): x=x+s.k4*sc(g[b][H],cm[Q,H])
                out['la',b,Q]=G.red(x)
        for (a,b) in ((0,0),(0,1),(1,1)):
            x=Z(('D',a,b))
            if s.k>1:
                for (p,q) in ((a,b),(b,a)):
                    for A in range(4):
                        if not g[p][A].any(): continue
                        for C in range(4):
                            if C!=A:
                                X=s.chi(f,A,C);L=f['la',q,C]
                                x=x+s.k5*sc(g[p][A],G.red(G.mul(X,L)-G.mul(L,X)))
            out['D',a,b]=G.red(x)
        return out
    def flow(s,f,g,order):
        """exp(theta.Q) f by Taylor recursion: phi(t)=sum t^m phi_m is the formal solution of phi'=V(phi)"""
        # Use Picard iteration: substituting exp map as an algebra automorphism: exp(d)f = sum d^m f/m!, d^m f computed by
        # noting d is the vector field V; iterate phi <- f + int V(phi). Keep coefficients in t.
        G=s.G
        ph=[dict(f)]
        # compute Taylor coefficients by evaluating V on truncated series at several t values is wasteful; use finite t-polynomials
        T=range(order+1)
        ser={n:[f[n]]+[G.zero(*s.shape(n)) for _ in range(order)] for n in f}
        for m in range(1,order+1):
            # evaluate V at t=1..m (distinct points) on the series truncated at m-1, interpolate coefficient t^(m-1)
            vals=[]
            pts=list(range(m+2*0)) if False else list(range(0,2*(m-1)+1))
            for t in pts:
                ft={n:G.red(sum((c*pow(t,j,P) if G.mod else c*float(t)**j) for j,c in enumerate(ser[n][:m]))) for n in f}
                vals.append(s.s(ft,g))
            w=interp(pts,m-1,G)
            for n in f:
                c=G.zero(*s.shape(n))
                for wi,v in zip(w,vals):
                    if wi: c=G.red(c+wi*v[n])
                ser[n][m]=G.red(c*(pow(m,P-2,P) if G.mod else 1/m))
        return {n:G.red(sum(ser[n])) for n in f}
def interp(pts,j,G):
    """weights giving coefficient t^j of polynomial of degree < len(pts)"""
    from fractions import Fraction
    import sympy as sp
    t=sp.symbols('t'); out=[]
    for i,a in enumerate(pts):
        q=sp.Integer(1)
        for b in pts:
            if b!=a: q=sp.expand(q*(t-b)/(a-b))
        c=sp.Poly(q,t).coeff_monomial(t**j) if len(pts)>1 else sp.Integer(1 if j==0 else 0)
        out.append(int(c.p)*pow(int(c.q),P-2,P)%P if G.mod else float(c))
    return out
