#!/usr/bin/env python3
"""Free-field correlators on the plane for the D535 collar checks (numpy, batched, double precision).

Operator list = ordered list of elementary fields, leftmost = outermost.  Fields:
  ('b',p,d) ('c',p,d) ('eta',p,d) ('xi',[(coef,p,d),...])   odd ghosts, d = number of derivatives
  ('e',q,p)            e^{q phi}, treated as even
  ('J',z) ('O',x) ('R',L)   odd markers: J=e^{-phi/2}S, O=e^{-phi}Delta S, R = the outer spin field
  ('G',p)              even: e^{phi}G^m (its phi charge included)
OPEs (SWY A.22-29): b c ~ 1/z, xi eta ~ 1/z, e^{q1}e^{q2} ~ z^{-q1q2}, dphi dphi ~ -1/z^2.
Common constants (spin/cocycle phase, disk normalisation) stripped; nothing else is.
"""
import numpy as np, math
FD=math.factorial
def _inv(p,q,d1,d2):       # d_p^d1 d_q^d2 1/(p-q)
    return (-1)**d1*FD(d1+d2)/(p-q)**(1+d1+d2)
def _det(rows,shape):
    n=len(rows)
    if n==0: return np.ones(shape,complex)
    M=np.zeros(shape+(n,n),complex)
    for i,r in enumerate(rows):
        for j,v in enumerate(r): M[...,i,j]=v
    return np.linalg.det(M)
RANK={'b':0,'c':1,'eta':2,'xi':3,'J':4,'O':5,'R':6}
def corr(ops,qR,selfzero=False,extra=None):
    """Correlator. qR = phi charge of R (-1/2, 1/2 or 3/2).  selfzero: drop contractions between
    coincident points (normal ordering of a composite).  extra(P,Tm): multiplies by a function of
    insertions of dphi and of the matter stress tensor (callables of the point s)."""
    odd=[o for o in ops if o[0] in RANK]
    inv=0
    for i in range(len(odd)):
        for j in range(i+1,len(odd)):
            inv+= RANK[odd[i][0]]>RANK[odd[j][0]]
    sgn=(-1)**inv
    B=[o for o in ops if o[0]=='b'];C=[o for o in ops if o[0]=='c']
    H=[o for o in ops if o[0]=='eta'];X=[o for o in ops if o[0]=='xi']
    pos={o[0]:o[1] for o in ops if o[0] in 'JOR'}
    E=[(o[1],o[2]) for o in ops if o[0]=='e']; G=[o[1] for o in ops if o[0]=='G']
    allp=[o[1] for o in B+C+H]+[t[1] for o in X for t in o[1]]+list(pos.values())+[p for _,p in E]+G
    shape=np.broadcast(*[np.asarray(p) for p in allp]).shape
    if len(C)-len(B)!=3 or len(H)!=len(X): raise ValueError('ghost count')
    def ctr(p,q,d1,d2):
        if selfzero and p is q: return 0.
        return _inv(p,q,d1,d2)
    rows=[[ctr(b[1],c[1],b[2],c[2]) for c in C] for b in B]
    for k in range(3):
        rows.append([ (FD(k)/FD(k-c[2])*np.asarray(c[1],complex)**(k-c[2]) if k>=c[2] else 0.) for c in C])
    nb,nh=len(B),len(H)
    val=sgn*(-1)**(nb*(nb-1)//2+nh*(nh-1)//2)*_det(rows,shape)
    rows=[[sum(cf*ctr(h[1],p,h[2],d) for cf,p,d in x[1]) for x in X] for h in H]
    val=val*_det(rows,shape)
    z,x,L=pos['J'],pos['O'],pos['R']
    # phi charges of every exponential
    q=[(-.5,z),(-1.,x),(qR,L)]+E+[(1.,p) for p in G]
    if abs(sum(a for a,_ in q)+2)>1e-12: raise ValueError('phi charge')
    # J,O,R: phi times matter.  matter 3pt of weights (5/8,1/2,5/8), or with one G and the excited partner
    if not G:
        ez,ex=qR/2-.75,qR-.5
        assert ez==round(ez) and ex==round(ex)
        val=val/(z-x)*(z-L)**int(ez)*(x-L)**int(ex)
    else:
        assert len(G)==1 and qR==.5
        p=G[0]
        val=val/((z-x)*(z-L))*((p-z)*(L-x)+(p-x)*(L-z))/(2*(p-L)**3)
    for (qa,pa) in E:                       # remaining exponentials: integer charges
        val=val*(pa-z)**int(qa/2)*(pa-x)**int(qa)
        pw=-qa*qR; assert pw==round(pw); val=val*(pa-L)**int(pw)
        for p in G: val=val*(pa-p)**int(-qa)
    for i in range(len(E)):
        for j in range(i): val=val*(E[j][1]-E[i][1])**int(-E[i][0]*E[j][0])
    if extra is not None:
        def P(s,d=0):                       # <dphi(s)> and derivative, self excluded
            r=0
            for a,p in q:
                if p is s: continue
                r=r-a*(1/(s-p) if d==0 else -1/(s-p)**2)
            return r
        def Tm(s):                          # Ward identity on (z-x)^-1/2 (z-L)^-3/4 (x-L)^-1/2
            assert not G
            dz=-.5/(z-x)-.75/(z-L); dx=.5/(z-x)-.5/(x-L); dL=.75/(z-L)+.5/(x-L)
            return (.625/(s-z)**2+.5/(s-x)**2+.625/(s-L)**2+dz/(s-z)+dx/(s-x)+dL/(s-L))
        val=val*extra(P,Tm)
    return val
def charge(ops): return sum({'J':-.5,'O':-1.}.get(o[0],0) if o[0]!='e' and o[0]!='G' else (o[1] if o[0]=='e' else 1.) for o in ops)
# ---- operators as sums  [(coef, ops)]
def mul(*fs):
    out=[(1.,[])]
    for f in fs: out=[(a*b,A+B) for a,A in out for b,B in f]
    return out
def add(*fs): return [t for f in fs for t in f]
def scal(k,f): return [(k*a,A) for a,A in f]
c=lambda p,d=0:[(1.,[('c',p,d)])]
b=lambda p,d=0:[(1.,[('b',p,d)])]
eta=lambda p,d=0:[(1.,[('eta',p,d)])]
xi=lambda p,d=0:[(1.,[('xi',[(1.,p,d)])])]
Xi=lambda u,y:[(1.,[('xi',[(1.,u,0),(-1.,y,0)])])]
ex=lambda q,p:[(1.,[('e',q,p)])]
J=lambda z:[(1.,[('J',z)])]
O=lambda x:[(1.,[('O',x)])]
Yd=lambda y:[(1.,[('xi',[(1.,y,1)]),('e',-2.,y)])]
V=lambda z:mul(c(z),J(z)); Y=lambda y:mul(c(y),Yd(y)); W=lambda x:mul(c(x),O(x))
def evaluate(T,inner,qR,X=None,jB=None):
    """<T [jB(s)] [X(p)] inner>.  T has phi charge fixed by its own exponentials plus qR; X, jB expanded
    into all components and the phi/ghost-allowed ones kept."""
    return sum(a*corr(A,qR) for a,A in mul(T,inner))
def pco(p):
    """SWY A.28 as a list of (kind, factory) terms, returned as (coef, ops, needs_dphi)."""
    return [(-.5,[('G',p)],None),(1.,[('c',p,0),('xi',[(1.,p,1)])],None),
            (-.25*2,[('eta',p,1),('e',2.,p),('b',p,0)],None),
            (-.25,[('eta',p,0),('e',2.,p),('b',p,1)],None),
            (-.25,[('eta',p,0),('e',2.,p),('b',p,0)],lambda P,Tm:2*P(p))]
def jB(s):
    """SWY A.25 without the total derivative; composites normal ordered (self contractions dropped)."""
    return [(1.,[('c',s,0)],lambda P,Tm:Tm(s)-P(s,1)-.5*P(s)**2),
            (1.,[('b',s,0),('c',s,0),('c',s,1)],None),
            (-1.,[('c',s,0),('eta',s,0),('xi',[(1.,s,1)])],None),
            (-.5,[('eta',s,0),('G',s)],None),
            (-.25,[('b',s,0),('e',2.,s),('eta',s,0),('eta',s,1)],None)]
def ok_counts(ops,qR):
    n=lambda k:sum(o[0]==k for o in ops)
    return n('c')-n('b')==3 and n('eta')==n('xi') and abs(charge(ops)+qR+2)<1e-9 and (n('G')==0 or qR==.5)
def with_op(T,terms,inner,qR):
    """<T terms inner>, T leftmost; only allowed components contribute."""
    tot=0
    for k,A,ex_ in terms:
        for a,Tt in T:
            for bb,I in inner:
                ops=Tt+A+I
                if ok_counts(ops,qR): tot=tot+a*bb*k*corr(ops,qR,selfzero=True,extra=ex_)
    return tot
def plain(T,inner,qR):
    tot=0
    for a,Tt in T:
        for bb,I in inner:
            if ok_counts(Tt+I,qR): tot=tot+a*bb*corr(Tt+I,qR)
    return tot
def QB(T,inner_fn,qR,rad=.8,N=256):
    """<T Q_B inner>: contour |s|=rad enclosing every inner point and no outer one."""
    s=(rad*np.exp(2j*np.pi*(np.arange(N)+.5)/N)).reshape(1,N)
    v=with_op(T,jB(s),inner_fn,qR)
    return np.mean(v*s,axis=-1)
