"""Asymmetric toroidal orbifolds of type II whose commuting pairs are all cyclic.
Gamma: even unimodular Narain lattice in an integral basis; group elements g=(M,phi):
 g e_p = exp(2 pi i phi_g(p)) e_{Mp},  phi_g(p) = a.p + (1/2) sum_{i<j} C_ij p_i p_j,  C = B - M^T B M.
Every torus sector Z[f^a,f^b] is obtained from the untwisted trace Z[1,f] by an SL(2,Z) word."""
import itertools, cmath, math
from fractions import Fraction as F
import numpy as np, sympy as sp

PI2=2j*math.pi
def e(x): return cmath.exp(PI2*float(x))

# ---------- lattice automorphisms with phases ----------
class Lat:
    def __init__(s,G):
        s.G=np.array(G,dtype=object); s.n=len(G)
        B=np.zeros((s.n,s.n),dtype=object)
        for i in range(s.n):
            B[i,i]=s.G[i,i]//2
            for j in range(i): B[i,j]=s.G[i,j]
        s.B=B
    def C(s,M): return (s.B-M.T.dot(s.B).dot(M))%2
class El:
    def __init__(s,L,M,a): s.L=L;s.M=M;s.a=[F(x)%1 for x in a];s.C=L.C(M)
    def phi(s,p):
        r=sum((s.a[i]*p[i] for i in range(s.L.n)),F(0))
        q=0
        for i in range(s.L.n):
            if p[i]%2:
                for j in range(i+1,s.L.n): q+=s.C[i,j]*p[j]
        return (r+F(int(q)%2,2))%1
    def __mul__(g,h):  # first h then g
        n=g.L.n; M=g.M.dot(h.M)
        a=[]
        for i in range(n):
            b=[0]*n;b[i]=1
            a.append(h.phi(b)+g.phi(list(h.M[:,i])))
        return El(g.L,M,a)
    def __eq__(g,h): return (g.M==h.M).all() and g.a==h.a
    def key(s): return (tuple(s.M.flatten()),tuple(s.a))

def nullspace_int(A):
    """integral basis (columns) of {x: A x=0}"""
    A=sp.Matrix(A); 
    from sympy.matrices.normalforms import smith_normal_form
    U,D,V=snf(np.array(A.tolist(),dtype=object))
    r=sum(1 for i in range(min(D.shape)) if D[i,i]!=0)
    return V[:,r:]
def snf(A):
    """U A V = D over Z"""
    A=np.array(A,dtype=object).copy(); m,n=A.shape
    U=np.array([[int(i==j) for j in range(m)] for i in range(m)],dtype=object)
    V=np.array([[int(i==j) for j in range(n)] for i in range(n)],dtype=object)
    t=0
    while t<min(m,n):
        nz=[(abs(A[i,j]),i,j) for i in range(t,m) for j in range(t,n) if A[i,j]!=0]
        if not nz: break
        _,i,j=min(nz)
        A[[t,i]]=A[[i,t]];U[[t,i]]=U[[i,t]];A[:,[t,j]]=A[:,[j,t]];V[:,[t,j]]=V[:,[j,t]]
        done=True
        for i in range(t+1,m):
            q=A[i,t]//A[t,t]
            if q: A[i]-=q*A[t];U[i]-=q*U[t]
            if A[i,t]: done=False
        for j in range(t+1,n):
            q=A[t,j]//A[t,t]
            if q: A[:,j]-=q*A[:,t];V[:,j]-=q*V[:,t]
            if A[t,j]: done=False
        if done:
            bad=[(i,j) for i in range(t+1,m) for j in range(t+1,n) if A[i,j]%A[t,t]]
            if bad: A[t]+=A[bad[0][0]];U[t]+=U[bad[0][0]]; continue
            t+=1
    return U,A,V

# ---------- world-sheet oscillators ----------
def eta(t):
    q=cmath.exp(PI2*t); r=cmath.exp(PI2*t/24)
    for n in range(1,80): r*=1-q**n
    return r
def th(a,b,t):
    return sum(cmath.exp(PI2*(t*(n+a)**2/2+(n+a)*b)) for n in range(-14-int(abs(a)),15+int(abs(a))))
def isint(x): return F(x).denominator==1

def osc(al,be,a,b,t):
    """4 complex planes (transverse), twists al (space), be (time); spin structure a,b in Z.
    Untwisted planes give eta^-2 (weights are cancelled by lattice / noncompact momenta)."""
    r=1
    for x,y in zip(al,be):
        r*=th(F(a,2)+x,F(b,2)+y,t)/eta(t)
        r*= eta(t)**-2 if isint(x) and isint(y) else eta(t)/th(F(1,2)+x,F(1,2)+y,t)
    return r
def osc_series(al,be,a,b,emax,shift_b=0):
    """low powers {exponent: coefficient} of osc for exponent<=emax, exact exponents"""
    ser={F(0):1}
    def mul(A,B,cut):
        R={}
        for x,c in A.items():
            for y,d in B.items():
                if x+y<=cut: R[x+y]=R.get(x+y,0)+c*d
        return R
    cut=F(emax)+3
    for x,y in zip(al,be):
        A=F(a,2)+x; Bb=F(b,2)+y; f={}
        for n in range(-6-int(abs(A)),7+int(abs(A))):
            ex=(n+A)**2/2-F(1,24)
            f[ex]=f.get(ex,0)+e((n+A)*Bb)
        inv={F(0):1}
        for n in range(1,4): inv=mul(inv,{F(n*k):1 for k in range(4)},F(3))
        f=mul(f,inv,F(4))   # theta/eta
        ser=mul(ser,f,cut)
        if isint(x) and isint(y):
            g={F(-1,12):1}
            for _ in range(2): g=mul(g,inv,F(3))
        else:
            A=F(1,2)+x;Bb=F(1,2)+y; d={}
            for n in range(-6-int(abs(A)),7+int(abs(A))):
                ex=(n+A)**2/2; d[ex]=d.get(ex,0)+e((n+A)*Bb)
            d={k:v for k,v in d.items() if abs(v)>1e-9}
            m=min(d); lead=d.pop(m); u={k-m:-v/lead for k,v in d.items()}
            s={F(0):1}; p={F(0):1}
            for _ in range(8):
                p=mul(p,u,F(3)); 
                for k,v in p.items(): s[k]=s.get(k,0)+v
            g={k-m+F(1,24):v/lead for k,v in s.items()}
            et={F(0):1}
            for n in range(1,4): et=mul(et,{F(0):1,F(n):-1},F(3))
            g=mul(g,et,F(3))
        ser=mul(ser,g,cut)
    return {k:v for k,v in ser.items() if k<=emax and abs(v)>1e-9}

def word(a,b,n):
    """word in S,T sending the pair (1,f) to (f^a,f^b) mod n. (x,y)->T:(x,x+y); S:(y,-x) or so; found by BFS"""
    start=(0,1); 
    if n==1: return ''
    seen={start:''}; Q=[start]
    while Q:
        s=Q.pop(0)
        if s==(a%n,b%n): return seen[s]
        for c,t in (('T',(s[0],(s[0]+s[1])%n)),('S',(s[1],(-s[0])%n))):
            if t not in seen: seen[t]=seen[s]+c;Q.append(t)
    raise ValueError

class Sector:
    """Orbit of Z[1,f]. planes: bl, br = time twists of 4 left / 4 right transverse planes, as rationals
    (their real values, not only mod 1, fix the spin lift). 'E' = inner products, Pfun gives right/left norms."""
    def __init__(s,L,f,bl,br,order):
        s.L=L;s.f=f;s.n=order;s.bl=[F(x) for x in bl];s.br=[F(x) for x in br]
        n=L.n
        I=np.array([[int(i==j) for j in range(n)] for i in range(n)],dtype=object)
        s.W=nullspace_int(f.M-I)         # basis of fixed lattice (columns)
        r=s.W.shape[1]; s.r=r
        ph=[f.phi(list(s.W[:,i])) for i in range(r)]
        N=1
        for x in ph: N=N*x.denominator//math.gcd(N,x.denominator)
        # sublattice on which the character is trivial
        if N>1:
            K=nullspace_int(np.array([[int(x*N) for x in ph]+[N]],dtype=object))[:r,:]
            U,D,V=snf(K); # columns span rank r lattice
            Lp=np.linalg.inv(np.array(U,dtype=float)); Lp=np.rint(Lp).astype(object).dot(D)[:,:r]
            Lp=np.array([[int(x) for x in row] for row in Lp],dtype=object)
        else: Lp=np.array([[int(i==j) for j in range(r)] for i in range(r)],dtype=object)
        s.X=s.W.dot(Lp) if r else s.W
        s.g=s.X.T.dot(L.G).dot(s.X) if r else np.zeros((0,0),dtype=object)
        gi=sp.Matrix(s.g.tolist()).inv() if r else None
        s.gi=[[F(int(gi[i,j].p),int(gi[i,j].q)) for j in range(r)] for i in range(r)] if r else []
        U,D,V=snf(s.g) if r else (None,None,None)
        s.D=[abs(D[i,i]) for i in range(r)]; s.U=U
        # discriminant group: mu integral covectors m modulo g Z^r ; U m mod D
        Ui=np.rint(np.linalg.inv(np.array(U,dtype=float))).astype(int).astype(object) if r else None
        s.reps=[]; s.idx={}
        for k in itertools.product(*[range(d) for d in s.D]):
            m=[int(x) for x in Ui.dot(np.array(k,dtype=object))] if r else []
            s.idx[k]=len(s.reps); s.reps.append(m)
        s.Dn=len(s.reps)
        R=np.array(s.reps,dtype=float).reshape(s.Dn,r); Gi=np.array([[float(x) for x in row] for row in s.gi]).reshape(r,r)
        s.pair=R@Gi@R.T
        s.q=[sum((F(m[i])*s.gi[i][j]*m[j] for i in range(r) for j in range(r)),F(0)) for m in s.reps]
        # initial vector: mu in Lambda/Lambda' with character
        c=np.zeros(s.Dn,complex)
        for t,m in enumerate(s.reps):
            x=[sum((s.gi[i][j]*m[j] for j in range(r)),F(0)) for i in range(r)]
            v=[sum((s.X[i][k]*x[k] for k in range(r)),F(0)) for i in range(n)]
            if all(isint(y) for y in v): c[t]=e(f.phi([int(y) for y in v]))
        s.c0=c
        # untwisted oscillator constant so that osc -> true trace
        s.cache={}
    def index(s,m):
        k=s.U.dot(np.array(m,dtype=object)) if s.r else []
        return s.idx[tuple(int(k[i])%s.D[i] for i in range(s.r))]
    def side(s,be,wordstr):
        """transform one chirality; returns dict (a,b)->(a',b',al,be,const)"""
        t0=0.137+0.913j; out={}
        z=[F(0)]*4
        for a in (0,1):
            for b in (0,1):
                al,bb,A,Bb=z[:],be[:],a,b
                # normalise: untwisted boson trace per twisted plane
                C=1
                for y in be:
                    if not isint(y): C*=2*math.sin(math.pi*float(y)) # |..|; phase fixed below
                # exact phase: compare leading term with 1/|1-w|^-2 q-expansion
                    if not isint(y):
                        t=1.7j; lhs=eta(t)/th(F(1,2),F(1,2)+y,t)*2*math.sin(math.pi*float(y))
                        q=cmath.exp(PI2*t); w=e(y); rhs=cmath.exp(-PI2*t/12)
                        for n in range(1,40): rhs/=(1-q**n*w)*(1-q**n/w)
                        C*=rhs/lhs
                for ch in wordstr:
                    t=t0
                    if ch=='T':
                        v=osc(al,bb,A,Bb,t+1); al2,bb2,A2,B2=al,[x+y for x,y in zip(al,bb)],A,A+Bb+1
                    else:
                        v=osc(al,bb,A,Bb,-1/t); k=sum(2 for x,y in zip(al,bb) if isint(x) and isint(y))
                        v*=cmath.sqrt(-1j*t)**k
                        al2,bb2,A2,B2=bb,[-x for x in al],Bb,-A
                    w=osc(al2,bb2,A2,B2,t)
                    if abs(w)<1e-7:   # vanishing (both periodic): regulate
                        ep=[F(1,1009),F(1,1013),F(1,1019),F(1,1021)]
                        v,w=s.reg(al,bb,A,Bb,ch,t,ep)
                    C*=v/w; al,bb,A,Bb=al2,bb2,A2,B2
                out[a,b]=(A,Bb,al,bb,C)
        return out
    @staticmethod
    def reg(al,bb,A,B,ch,t,ep):
        """same transformation on the fermions with a small time/space twist added (bosons untouched)"""
        def fo(x,y,a,b,tt,xx,yy):
            r=1
            for i in range(4):
                r*=th(F(a,2)+x[i],F(b,2)+y[i],tt)/eta(tt)
                r*= eta(tt)**-2 if isint(xx[i]) and isint(yy[i]) else eta(tt)/th(F(1,2)+xx[i],F(1,2)+yy[i],tt)
            return r
        # extrapolate ratio as ep->0
        res=[]
        for sc in (F(1),F(1,10),F(1,100),F(1,1000)):
            x=[p+sc*q for p,q in zip(al,ep)]; y=[p+sc*q*F(3,7) for p,q in zip(bb,ep)]
            if ch=='T': v=fo(x,y,A,B,t+1,al,bb); x2,y2=x,[p+q for p,q in zip(x,y)];a2,b2=A,A+B+1; al2,bb2=al,[p+q for p,q in zip(al,bb)]
            else:
                k=sum(2 for p,q in zip(al,bb) if isint(p) and isint(q))
                v=fo(x,y,A,B,-1/t,al,bb)*cmath.sqrt(-1j*t)**k; x2,y2=y,[-p for p in x];a2,b2=B,-A; al2,bb2=bb,[-p for p in al]
            w=fo(x2,y2,a2,b2,t,al2,bb2); res.append(v/w)
        return res[-1],1
    def transform(s,a,b):
        w=word(a,b,s.n)
        if w in s.cache: return s.cache[w]
        c=s.c0.copy()
        for ch in w:
            if ch=='T': c=c*np.array([e(q/2) for q in s.q])
            else: c=(np.exp(-2j*np.pi*s.pair)@c)/math.sqrt(s.Dn)
        r=(c,s.side(s.bl,w),s.side(s.br,w)); s.cache[w]=r; return r
GSO={(0,0):1,(0,1):-1,(1,0):-1,(1,1):1}
def gso_series(side,typ,emax):
    """GSO-projected NS (typ 0) or R (typ 1) series of the transformed sector; b=1,a=1 sign as in IIB"""
    R={}
    for (a,b),(A,B,al,be,C) in side.items():
        if A%2!=typ: continue
        for k,v in osc_series(al,be,A,B,emax).items():
            R[k]=R.get(k,0)+v*C*GSO[a,b]/2*(-1 if typ else 1)*(1)
    return {k:v for k,v in R.items() if abs(v)>1e-7}
