# Exact list of massless multiplets of the Q8 (or cyclic) orbifold at any point of the vector moduli space.
# Reuses only ../referee-orbifold (lattice, lifts, canonical twisted traces). All lattice arithmetic is in Fractions.
import sys, os
_here=os.path.dirname(os.path.abspath(__file__)); _r=os.path.join(_here,'..','referee-orbifold')
sys.path.insert(0,_r); os.chdir(_r)
from scan import *
from smith import smith
from inv import fixed_all, sub_trivial
os.chdir(_here)
from collections import defaultdict, Counter
Bi=vF(np.array(B.inv().tolist(),dtype=object)); fl=math.floor
def isq(x):      # floor sqrt of nonneg Fraction as an integer upper bound helper: smallest integer >= sqrt(x)
    n=math.isqrt(fl(x)); return n if n*n>=x else n+1
def ldl(Q):      # Q positive definite: q(y)=sum d_i (y_i+sum_{j>i} u_ij y_j)^2
    n=len(Q); Q=[[F(t) for t in r] for r in Q]; d=[0]*n; u=[[F(0)]*n for _ in range(n)]
    for i in range(n):
        d[i]=Q[i][i]; assert d[i]>0,'not definite'
        for j in range(i+1,n): u[i][j]=Q[i][j]/d[i]
        for a in range(i+1,n):
            for b in range(i+1,n): Q[a][b]-=u[i][a]*u[i][b]*d[i]
    return d,u
def shell(Q,s,R):  # all y in Z^n+s with q(y)=R, exactly. Finite: |y_i+centre|<=sqrt(rest/d_i) at each step.
    n=len(Q); d,u=ldl(Q); out=[]
    def rec(i,y,left):
        if i<0:
            if left==0: out.append(list(y))
            return
        c=sum((u[i][j]*y[j] for j in range(i+1,n)),F(0)); b=isq(left/d[i])
        lo=math.ceil(-b-c-s[i]); hi=fl(b-c-s[i])
        for z in range(lo,hi+1):
            t=z+s[i]; e=left-d[i]*(t+c)**2
            if e>=0: y[i]=t; rec(i-1,y,e)
    rec(n-1,[F(0)]*n,F(R)); return out
def reduce_basis(W,Q):   # pairwise size reduction of integer kernel basis (speed only)
    W=[list(w) for w in W.T]; q=lambda a,b:sum(x*Q[i][j]*y for i,x in enumerate(a) if x for j,y in enumerate(b) if y)
    ch=True
    while ch:
        ch=False; W.sort(key=lambda w:q(w,w))
        for a in range(len(W)):
            for b in range(len(W)):
                if a!=b:
                    m=round(q(W[a],W[b])/q(W[b],W[b]))
                    if m:
                        n=[x-m*y for x,y in zip(W[a],W[b])]
                        if q(n,n)<q(W[a],W[a]): W[a]=n; ch=True
    return np.array(W,dtype=object).T
def momenta(g,fs,norm):
    """All p in K_g*+v_g with p.f=0 for every f in fs and p.p=norm<0 (or 0 -> p=0). fs ambient rational vectors
    such that the orthogonal complement of fs in K_g is negative definite."""
    V,Gk,Gi=kdata(g); r=V.shape[1]; ch=np.array([g.s(V[:,a]) for a in range(r)],dtype=object)
    # p=V Gi y, y=n+ch, n integer.  p.f=0 : row_f.y=0
    rows=[]
    for f in fs:
        w=(Bf.dot(V)).T.dot(et).dot(f); row=Gi.dot(w)      # p.f=y.Gi.w
        D=math.lcm(*[t.denominator for t in row]); rows.append([int(t*D) for t in row])
    A=np.array(rows,dtype=object); U,S,W=smith(A); rk=sum(S[k,k]!=0 for k in range(min(S.shape)))
    rhs=U.dot(-A.dot(ch)); n0=[F(0)]*r
    for k in range(len(rows)):
        if k<rk:
            t=F(rhs[k])/int(S[k,k])
            if t.denominator!=1: return []
            n0[k]=t
        elif rhs[k]!=0: return []
    y0=W.dot(np.array(n0,dtype=object))+ch; Wk=W[:,rk:]
    if Wk.shape[1]==0:
        p=Bf.dot(V.dot(Gi.dot(y0))); return [p] if nrm(p)==norm else []
    Qm=-(Gi); Wk=reduce_basis(Wk,(Wk.T,Qm)[1])
    Q=Wk.T.dot(Qm).dot(Wk); lin=Wk.T.dot(Qm).dot(y0); c=inv(Q).dot(lin)
    const=y0.dot(Qm).dot(y0)-c.dot(Q).dot(c)      # -p^2 = Q(z+c)+const
    R=-F(norm)-const
    if R<0: return []
    out=[]
    for z in shell(Q.tolist(),list(c),R):
        zz=np.array(z,dtype=object)-c; p=Bf.dot(V.dot(Gi.dot(y0+Wk.dot(zz)))); 
        assert nrm(p)==norm and all(p.dot(et).dot(f)==0 for f in fs) and incoset(g,p); out.append(p)
    return out
V0=fixed_all([Mi,Mj]); I0=[Bf.dot(V0[:,a]) for a in range(3)]; GI=np.array([[ipx.dot(et).dot(y) for y in I0] for ipx in I0],dtype=object); GIi=inv(GI)
def projI(p): return sum((c*v for c,v in zip(GIi.dot(np.array([p.dot(et).dot(v) for v in I0],dtype=object)),I0)),0*p)
_tr={}
def trace(name,g,p):
    k=(name,tuple(p))
    if k not in _tr: _tr[k]=complex(gauss(g,[p])[0]*OC*FERM)
    return _tr[k]
class Model:
    def __init__(s,ai,aj,group='Q8'):
        s.group=group; gi=Lift(Mi,ai); gj=Lift(Mj,aj); s.m=gi*gi; s.id=str(gi.a)+str(gj.a)
        s.o4={'Q8':{'i':gi,'j':gj,'k':gi*gj},'Z4':{'i':gi},'Z2':{}}[group]; s.nel={'Q8':4,'Z4':2,'Z2':1}[group]
        s.deg=2                                # sqrt(det(1-M)/|K*/K|) in the -1 sector
        assert F(16)/det(kdata(s.m)[1])==4
        for g in s.o4.values(): assert F(16)/det(kdata(g)[1])==1 or group=='Z4'
    def hypers(s,fs):
        """half-hyper counts by gauge charge. returns dict sector-> {charge vector: number of half-hypers}"""
        res={}
        ps=momenta(s.m,fs,-1); cur=defaultdict(complex)
        key=(lambda p:tuple(projI(p))) if s.group=='Q8' else (lambda p:())
        for p in ps:
            cur[key(p)]+=s.deg
            for h,g in s.o4.items():
                if (act(g.M,p)==p).all(): cur[key(p)]+=trace((s.id,h),g,p)
        o={}
        for k,c in cur.items():
            c=c/s.nel; assert abs(c-round(c.real))<1e-7 and round(c.real)>=0,(k,c)
            if round(c.real): o[k]=round(c.real)
        res['-1']=o; res['raw']=len(ps)
        for h,g in s.o4.items():
            cc=Counter(key(p) for p in momenta(g,fs,F(-1,2))); res[h]=dict(cc)
        return res
    def vectors(s):
        """untwisted: right NS 3 spacetime + invariant internal, RR; twisted: p=0 in coset with a right spinor"""
        ninv={'Q8':2,'Z4':3,'Z2':5}[s.group]; rr={'Q8':2,'Z4':4,'Z2':8}[s.group]
        # Z2: H0 (4) x spinor(8) all allowed: (2spin x 2)x(2spin x 4)=8 vectors; projection by nel
        d={'untw':1+ninv+rr}; z=0*X['i']
        if incoset(s.m,z): d['-1']=2*4//s.nel       # T(2) x 4 (right spinor =2spin x 4); i,j,k traceless on the spinor
        for h,g in s.o4.items():
            if incoset(g,z): d[h]=2 if s.group=='Q8' else 4
        return d
    def count(s,fs):
        H=s.hypers(fs); v=s.vectors(); n=sum(sum(H[h].values()) for h in H if h!='raw'); assert n%2==0
        for h in H:       # CPT: charge q and -q
            if h!='raw' and s.group=='Q8': assert all(H[h].get(tuple(-t for t in q),0)==c for q,c in H[h].items()),h
        return sum(v.values()),n//2,v,H
file0,file21=ph_files()
