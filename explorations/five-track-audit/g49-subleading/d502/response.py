"""Exact first-order response Z1 of the integrated flux partition function, order by order in F (kappa)."""
from cohomology import *
from functools import lru_cache
d=1
dinv=inv(d)
# polynomials in (u powers may be negative), g, kappa,z: key=(pu,pg,pF,pz2i) ; treat z^j (z^2-1)^i averaged at the end -> keep poly in z
# term: dict {(pu,pg,pF,pz):c}
def pm(a,b):
    r=defaultdict(int)
    for k,c in a.items():
        for l,e_ in b.items(): r[tuple(map(int.__add__,k,l))]+=c*e_
    return {k:v%P for k,v in r.items() if v%P}
def pa(a,b,c=1):
    r=dict(a)
    for k,v in b.items():
        t=(r.get(k,0)+c*v)%P
        if t:r[k]=t
        else:r.pop(k,None)
    return r
C1={(0,0,0,0):1}
# fermion propagators <xi_i xi_j>=g (M^-1)_ij, exponent -(1/2g) xi M xi ; s handled via half powers: use pu in units of s (pu counts s), u=s^2
fn=[n for n in F if n[0] in('mu','mub','la')]; fidx={n:i for i,n in enumerate(fn)}
import sympy as sp
def prop():
    # entries as dict chi-poly: list of (coef, s power, chi name or None)
    pr={}
    def setp(a,b,val):
        pr[(a,b)]=val; pr[(b,a)]=[(-c,s,x) for c,s,x in val]
    # S_f = s*la0A mu^A - s*la1A mub^A - chiL_{AC} mu^A mub^C.  M_{la0A,mu A}=s, M_{la1A,mubA}=-s, M_{muA,mubC}=-chiL_AC
    # M=[[0,A],[-A^T,B]] with x=la,y=(mu,mub): M^-1=[[A^-T B A^-1, -A^-T],[A^-1,0]]
    for A in range(4):
        setp(('la',0,A),('mu',A),[(-1,-1,None)])
        setp(('la',1,A),('mub',A),[(1,-1,None)])
    for A in range(4):
        for C in range(4):
            # (A^-T B A^-1)_{la0A,la1C}= (1/s) B_{muA,mubC} (-1/s) = chiL_AC/s^2
            x=chiL(A,C)
            if x: setp(('la',0,A),('la',1,C),[(c if c<P//2 else c-P,-2,B[[i for i,e_ in enumerate(k[0]) if e_][0]]) for k,c in x.items()])
    return pr
PR=prop()
def wick(fs):
    """expectation of product of fermion names -> list of (coef, spow, g pow, tuple chi names)"""
    if not fs: return [(1,0,0,())]
    if len(fs)&1: return []
    a=fs[0]; out=[]
    for j in range(1,len(fs)):
        v=PR.get((a,fs[j]))
        if not v: continue
        sg=-1 if (j-1)&1 else 1
        for c2,s2,g2,x2 in wick(fs[1:j]+fs[j+1:]):
            for c1,s1,x1 in v: out.append((sg*c1*c2,s1+s2,1+g2,x2+((x1,) if x1 else ())))
    return out
chipair={}
for a,b,s in [((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1)]:
    chipair[(('X',)+a,('X',)+b)]=s; chipair[(('X',)+b,('X',)+a)]=s
i2=inv(2)
def chiw(xs):
    """-> coef, number of pairs"""
    if not xs: return 1
    if len(xs)&1: return 0
    t=0
    for j in range(1,len(xs)):
        s=chipair.get((xs[0],xs[j]))
        if s: t+=s*chiw(xs[1:j]+xs[j+1:])
    return t
@lru_cache(None)
def Dmom(n00,n01,n11,f00,f01,f11):
    """E[D00^n00 D01^n01 D11^n11] F00^f00.. -> poly (pu(s),pg,pF,pz)"""
    from math import comb,factorial
    # D00=-F00+a, D11=-F11+b, <ab>=g/(2d); D01=-F01-u/4d+t, <tt>=-g/(4d)
    res={}
    k2d=inv(2*d); k4d=inv(4*d)
    for j in range(min(n00,n11)+1):
        c=comb(n00,j)*comb(n11,j)*factorial(j)*pow(k2d,j,P)
        e0=n00-j+f00; e1=n11-j+f11
        if e0!=e1: continue
        c*=(-1)**(n00-j+n11-j)
        base={(0,0,0,0):1}
        for _ in range(e0): base=pm(base,{(0,0,2,2):1,(0,0,2,0):P-1})
        # D01 part
        for q in range(0,n01//2+1):
            # t^(2q)
            ff=1
            for x in range(1,2*q,2): ff*=x
            cc=comb(n01,2*q)*ff*pow(-k4d,q,P)
            m=n01-2*q
            poly={(0,0,f01,f01):1}
            for _ in range(m): poly=pm(poly,{(0,0,1,1):P-1,(2,0,0,0):(-k4d)%P})
            x=pm(pm(base,poly),{(0,j+q,0,0):c*cc%P}); res=pa(res,x)
    return tuple(res.items())
def expO(x):
    """expectation at fixed u of antifield-free, ghost-free poly"""
    tot={}
    for (b,f),c in x.items():
        nd={B[i]:e_ for i,e_ in enumerate(b) if e_}
        if any(n[0] in('*','g') for n in nd) or any(F[i][0] in('*','c') for i in range(len(F)) if f>>i&1): continue
        if nd.get(('w',1)) or nd.get(('wb',0)): continue
        ps=nd.get(('w',0),0)+nd.get(('wb',1),0); pg=nd.get(('gs',),0)
        xs=[]
        for n,e_ in nd.items():
            if n[0]=='X': xs+= [n]*e_
        fs=[F[i] for i in range(len(F)) if f>>i&1]
        dm=dict(Dmom(*[nd.get(('D',)+k,0) for k in((0,0),(0,1),(1,1))],*[nd.get(('F',)+k,0) for k in((0,0),(0,1),(1,1))]))
        if not dm: continue
        for cf,sf,gf,xf in wick(fs):
            allx=xs+list(xf); w=chiw(allx)
            if not w: continue
            k=len(allx)//2
            tot=pa(tot,pm(dm,{(ps+sf-2*k,pg+gf+k,0,0):c*cf*w*pow(i2,k,P)%P}))
    return tot
def finish(tot,order,scale):
    """multiply by exp(-F01 u/g), pick F order, average z, do u integral with u^2 exp(-u^2/(8 d g)) ; returns value; all reduced to single moment"""
    from math import factorial
    val=0; par=None
    for (s,pg,pF,pz),c in tot.items():
        n=order-pF
        if n<0: continue
        assert s%2==0
        pu=s//2+n+2; c=c*(-1)**n*inv(factorial(n))%P; pgg=pg-n
        pz_=pz+n
        if pz_&1: continue
        c=c*inv(pz_+1)%P
        # moment M(pu)=int u^pu e^{-c u^2/g}: reduce with c=1/(8d): M(n)=(n-1) g 4d M(n-2)
        assert pu>=0 and pu!=-1,(pu)
        base=pu%2; par=base if par is None else par; assert par==base
        lim=1 if base else 0
        k=pu
        while k>lim: c=c*(k-1)*4*d%P; k-=2; pgg+=1
        val+=c
        ge=pgg
    return val%P
def Z0(order): return finish(C1,order,0)
def fcoef(O):
    """O contains f * sum(+- phi* c T phi): read from w*_0 c w_0 f  -> f poly"""
    ws=1<<fi[S('w',0)]; cb=1<<fi[('c',)]
    ref=mul(mul(V('*','w',0),V('c')),V('w',0)); (k0,c0),=ref.items()
    r={}
    for (b,f),c in O.items():
        if f==ws|cb and b[bi[('w',0)]]>=1:
            bb=tuple(x-y for x,y in zip(b,k0[0]))
            r[(bb,0)]=c*inv(c0)%P
    return r
def Z1(O,order):
    e=expO(O); e={(a,b-1,c,x):(-v)%P for (a,b,c,x),v in e.items()}
    f=fcoef(O)
    if f: e=pa(e,expO(f))
    return finish(e,order,0)
def rat(x):
    for q in range(1,200000):
        p=x*q%P
        if p>P//2: p-=P
        if abs(p)<200000: return f"{p}/{q}"
    return "?"
