"""Independent check of the matter rule in D = N+1 dimensions (N = dimension of space), in exact fractions.
Take a random polynomial metric perturbation h_ab(t,x): every component, no symmetry, any time dependence. Its linear
Einstein tensor DEFINES a conserved source. The edge stays at t=0, r=R=1. Find dA, find the two null cones from the edge by
the first-order eikonal equation, and integrate dV_D. No light-cone slide, Raychaudhuri or conformal-current argument is used.
  (1)  -d(A - c V_D) = int beta G_00 - (1/4R^2) int_D F G^a_a ,  c = N(N-1)/2R^2 ,  F=(R-|t|)^2-r^2     (all matter)
  (2)  the same without the last term when the trace is zero (h is shifted by 2 w eta to make it so)
  (3)  the flux of the conformal boost through p's cone equals the slice integral only when the trace is zero."""
from fractions import Fraction as Q
import random
def add(p,q,c=1):
    r=dict(p)
    for k,v in q.items():
        r[k]=r.get(k,0)+c*v
        if r[k]==0: del r[k]
    return r
def d(p,i):
    return {k[:i]+(k[i]-1,)+k[i+1:]:v*k[i] for k,v in p.items() if k[i]}
def xmul(p,i): return {k[:i]+(k[i]+1,)+k[i+1:]:v for k,v in p.items()}
def tt(p):  return {(k[0]+2,)+k[1:]:v/((k[0]+1)*(k[0]+2)) for k,v in p.items()}
def avg(a,N):                                   # average of a monomial over the unit sphere in N dimensions
    if any(x%2 for x in a): return Q(0)
    num=1
    for x in a:
        for j in range(1,x,2): num*=j
    den=1
    for j in range(sum(a)//2): den*=N+2*j
    return Q(num,den)
def ang(p,N,direction=0):                       # angular average -> {(power of t, power of r):c}
    o={}                                        # 'direction' = number of unit-vector factors stored as extra x powers
    for k,v in p.items():
        c=v*avg(k[1:],N)
        if c: o[(k[0],sum(k[1:])-direction)]=o.get((k[0],sum(k[1:])-direction),0)+c
    return o
# one-variable polynomials in r as dicts
def padd(a,b): 
    r=dict(a)
    for k,v in b.items(): r[k]=r.get(k,0)+v
    return r
def pmul(a,b):
    r={}
    for i,x in a.items():
        for j,y in b.items(): r[i+j]=r.get(i+j,0)+x*y
    return r
def ppow(a,n):
    r={0:Q(1)}
    for _ in range(n): r=pmul(r,a)
    return r
def pint(a): return sum((v/(k+1) for k,v in a.items()),Q(0))           # int_0^1
def prim1(a):                                                            # int_r^1
    r={0:Q(0)}
    for k,v in a.items(): r[0]+=v/(k+1); r[k+1]=r.get(k+1,0)-v/(k+1)
    return r
def on(f,s):                                    # f(t,r) at t = s(1-r)
    r={}
    for (a,b),v in f.items(): r=padd(r,{k+b:v*c for k,c in ppow({0:Q(s),1:Q(-s)},a).items()})
    return r
def dia(f,N,F=False):                           # int over the diamond / sphere area of (F) f r^(N-1)
    tot=Q(0)
    for s in (1,-1):
        for (a,b),v in f.items():
            v=v*s**a
            # int_0^{1-r} t^a [ (1-t)^2 - r^2 ] dt
            terms=[(a,{0:Q(1)})] if not F else [(a,{0:Q(1),2:Q(-1)}),(a+1,{0:Q(-2)}),(a+2,{0:Q(1)})]
            for m,c in terms:
                tot+=v*pint(pmul(pmul(c,ppow({0:Q(1),1:Q(-1)},m+1)),{b+N-1:Q(1,m+1)}))
    return tot
def run(N,traceless,deg=4,nterm=5):
    n=N-1; D=N+1; I=range(D); eta=[-1]+[1]*N
    def rp():
        p={}
        for _ in range(nterm):
            k=[0]*D
            for _ in range(random.randint(0,deg)): k[random.randrange(D)]+=1
            p[tuple(k)]=Q(random.randint(-5,5))
        return {k:v for k,v in p.items() if v}
    h=[[None]*D for _ in I]
    for a in I:
        for b in range(a,D): h[a][b]=h[b][a]=rp()
    def box(p):
        r={}
        for a in I: r=add(r,d(d(p,a),a),eta[a])
        return r
    def R1f():
        tr={}; dd={}
        for a in I:
            tr=add(tr,h[a][a],eta[a])
            for b in I: dd=add(dd,d(d(h[a][b],a),b),eta[a]*eta[b])
        return add(dd,box(tr),-1),tr
    if traceless:
        S,_=R1f(); S={k:v/(2*(D-1)) for k,v in S.items()}; w={}
        while S:                                # box w = S, term by term
            w0={k:-v for k,v in tt(S).items()}; w=add(w,w0); S=add(S,box(w0),-1)
        for a in I: h[a][a]=add(h[a][a],w,2*eta[a])
    R1,tr=R1f()
    div=[{} for _ in I]
    for b in I:
        for c in I: div[b]=add(div[b],d(h[c][b],c),eta[c])
    def G(a,b):
        r=add(add(d(div[b],a),d(div[a],b)),box(h[a][b]),-1); r=add(r,d(d(tr,a),b),-1); r={k:v/2 for k,v in r.items()}
        return add(r,R1,Q(-eta[a],2)) if a==b else r
    GG=[[G(a,b) for b in I] for a in I]
    for b in I:                                 # conservation
        c={}
        for a in I: c=add(c,d(GG[a][b],a),eta[a])
        assert not c
    # geometry, divided by the area of the unit sphere
    sp={}; 
    for i in range(1,D): sp=add(sp,h[i][i])
    def nn(M,s):                                # M(l,l), l=(1,s rhat): three pieces with 0,1,2 unit vectors
        o=ang(M[0][0],N); 
        for i in range(1,D):
            for k,v in ang(xmul(M[0][i],i),N,1).items(): o[k]=o.get(k,0)+2*s*v
            for j in range(1,D):
                for k,v in ang(xmul(xmul(M[i][j],i),j),N,2).items(): o[k]=o.get(k,0)+v
        return o
    rr={}
    for i in range(1,D):
        for j in range(1,D):
            for k,v in ang(xmul(xmul(h[i][j],i),j),N,2).items(): rr[k]=rr.get(k,0)+v
    dA=sum((v for k,v in ang(sp,N).items() if k[0]==0),Q(0))/2-sum((v for k,v in rr.items() if k[0]==0),Q(0))/2
    shift=Q(0)
    for t,s in ((1,-1),(-1,1)):                 # future sheet: ray (1,-rhat); past sheet: ray -(1,+rhat)
        dl={k:v/2 for k,v in prim1(on(nn(h,s),t)).items()}; shift+=pint(pmul(dl,{N-1:Q(1)}))
    dV=dia(ang(tr,N),N)/2+shift
    geo=-(dA-Q(N*(N-1),2)*dV)
    e00={}
    for (a,b),v in ang(GG[0][0],N).items():
        if a==0: e00[b]=e00.get(b,0)+v
    E=pint(pmul(e00,{N-1:Q(1,2),N+1:Q(-1,2)}))
    trG={}
    for a in I: trG=add(trG,GG[a][a],eta[a])
    X=dia(ang(trG,N),N,True)/4
    # flux of zeta through p's cone: t=u-1, r=u, zeta = (u-u^2/R) l there, l=(1,+rhat)
    fl=pint(pmul(on(nn(GG,1),-1),{N:Q(1),N+1:Q(-1)}))
    assert geo==E-X
    if traceless: assert not trG and X==0 and fl==E and geo==E
    return geo,E,X,fl
random.seed(37)
for N in (2,3,4,5,6):
    m=8 if N<6 else 3
    for tl in (False,True):
        L=[run(N,tl) for _ in range(m)]; g,E,X,fl=next((x for x in L if x[1]!=0),L[0])
        print(f'D={N+1} {"traceless" if tl else "any trace"}: {m} random sources, exact.  e.g. -d(A-cV)={g}, energy={E}, trace term={X}, cone flux={fl}')
