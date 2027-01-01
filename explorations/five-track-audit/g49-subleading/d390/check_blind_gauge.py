#!/usr/bin/env python3
"""Checks for BLIND-GAUGE.md.  Sections 1-4 were fixed before PURE-D1-MEASURE.md was opened; 5 and 6 came after.

Everything acts on one NS Fock space (b,c; xi,eta; phi; psi; J), exact rationals, so Grassmann signs are automatic.
Lambda = c dxi e^{-2phi}; xi^1 = c dc dxi e^{-2phi}; phi = c e^{-phi} psi with N^2=8, so N X phi contains sqrt(2) c J and weight h=phi^2.
Strip legs: i (in), 1, 2 (the phis, 2 later), o (out).  Long stubs: only L0=0 states on the legs.  One process, one thread."""
import os
for v_ in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v_]='1'
import itertools, mpmath as mp
# ---------------------------------------------------------------- 0. Fock space
from fractions import Fraction as F
from functools import lru_cache
# state: (bc:frozenset-> sorted tuple of creation modes, xe tuple, q, phi-osc tuple, psi tuple, J tuple)
# fermion order: bc, xe, e^{q phi}, psi.  creation ops labelled ('b',n) etc; store as sorted tuples; leftmost first
# bc creation on |0>: c_n n<=1, b_n n<=-2.  xi_n n<=0, eta_n n<=-1. psi_r r<0 (stored 2r)
def add(d,k,v):
    if v==0: return
    x=d.get(k,0)+v
    if x==0: d.pop(k,None)
    else: d[k]=x
def ferm_act(tup,typ,n,creates,pair):
    """act mode on sorted tuple; returns (newtuple,sign) or None"""
    if creates(typ,n):
        m=(typ,n)
        if m in tup: return None
        lst=list(tup); i=0
        while i<len(lst) and lst[i]<m: i+=1
        lst.insert(i,m); return tuple(lst),(-1)**i
    m=pair(typ,n)
    if m not in tup: return None
    i=tup.index(m); return tup[:i]+tup[i+1:],(-1)**i
cbc=lambda t,n:(n<=1 if t=='c' else n<=-2)
pbc=lambda t,n:('b' if t=='c' else 'c',-n)
cxe=lambda t,n:(n<=0 if t=='x' else n<=-1)
pxe=lambda t,n:('e' if t=='x' else 'x',-n)
def lev(s):
    bc,xe,q,ph,ps,J=s
    return F(-sum(n for _,n in bc)-sum(n for _,n in xe)+sum(ph)+sum(J))-F(sum(ps),2)-F(q*q,2)-q
def par(s): return (len(s[0])+len(s[1])+s[2]+len(s[4]))%2
VAC=((),(),0,(),(),())
def mode(st,typ,n):
    out={}
    for s,v in st.items():
        bc,xe,q,ph,ps,J=s
        if typ in 'bc':
            r=ferm_act(bc,typ,n,cbc,pbc)
            if r: add(out,(r[0],xe,q,ph,ps,J),v*r[1])
        elif typ in 'xe':
            r=ferm_act(xe,typ,n,cxe,pxe)
            if r: add(out,(bc,r[0],q,ph,ps,J),v*r[1]*(-1)**len(bc))
        elif typ=='p': # psi_{n/2}, n odd int
            sg=(-1)**((len(bc)+len(xe)+q)%2)
            if n<0:
                if n in ps: continue
                l=list(ps);i=0
                while i<len(l) and l[i]<n:i+=1
                l.insert(i,n); add(out,(bc,xe,q,ph,tuple(l),J),v*sg*(-1)**i)
            else:
                if -n not in ps: continue
                i=ps.index(-n); add(out,(bc,xe,q,ph,ps[:i]+ps[i+1:],J),v*sg*(-1)**i)
        elif typ=='J': # [J_m,J_n]=m delta
            if n<0: add(out,(bc,xe,q,ph,ps,tuple(sorted(J+(-n,)))),v)
            elif n>0:
                k=J.count(n)
                if k:
                    l=list(J); l.remove(n); add(out,(bc,xe,q,ph,ps,tuple(l)),v*k*n)
    return out
# e^{a phi}: dphi(z)=sum phi_n z^{-n-1}, [phi_m,phi_n]=-m delta. d phi(z) e^{q phi}(0) ~ -q/z e^{q phi}
# e^{a phi}(z)|q> : z^{-aq} exp(a sum_{n>0} phi_{-n} z^n/n) exp(-a sum_{n>0} phi_n z^{-n}/n)
# store osc ph: list of n for phi_{-n}
@lru_cache(None)
def expcre(a,N):
    """coeff of z^N in exp(a sum phi_{-n} z^n/n) as dict of sorted tuples"""
    if N==0: return {():F(1)}
    # N*P_N = sum_k a phi_{-k} P_{N-k}
    o={}
    for k in range(1,N+1):
        for t,v in expcre(a,N-k).items(): add(o,tuple(sorted(t+(k,))),v*F(a,N))
    return o
@lru_cache(None)
def expann(a,ph):
    """exp(-a sum phi_n z^{-n}/n) on ph: phi_n removes: [phi_n,phi_{-n}]=-n -> -a/n * -n = +a z^{-n} shift. returns {(removed level, rest):coeff}"""
    from itertools import product
    from collections import Counter
    from math import comb
    c=Counter(ph); items=sorted(c.items()); o={}
    for ks in product(*[range(m+1) for _,m in items]):
        co=F(1);rem=0;rest=[]
        for (n,m),k in zip(items,ks):
            co*=comb(m,k)*F(a)**k; rem+=n*k; rest+= [n]*(m-k)
        add(o,(rem,tuple(rest)),co)
    return o
def expmode(st,a,dl,maxosc=None):
    """component of e^{a phi}(z=1) that changes L0 by dl (Fraction). total osc change + charge change."""
    out={}
    for s,v in st.items():
        bc,xe,q,ph,ps,J=s
        sg=(-1)**((a*(len(bc)+len(xe)))%2)
        d0=-F((q+a)**2,2)-(q+a)+F(q*q,2)+q
        for (rem,rest),c1 in expann(a,ph).items():
            N=dl-d0+rem
            if N<0 or N.denominator!=1: continue
            for t,c2 in expcre(a,int(N)).items():
                add(out,(bc,xe,q+a,tuple(sorted(rest+t)),ps,J),v*sg*c1*c2)
    return out
def maxlow(s,f):
    """largest amount by which field f can lower L0 on state s (upper bound)"""
    bc,xe,q,ph,ps,J=s
    if f[0] in 'bc': return F(2+max([-n for t,n in bc]+[0]))
    if f[0] in 'xe': return F(1+max([-n for t,n in xe]+[0]))
    if f[0]=='p': return F(max([-n for n in ps]+[-1]),2)
    if f[0]=='J': return F(max(J+(-1,)))
    a=f[1]; d0=-F((q+a)**2,2)-(q+a)+F(q*q,2)+q
    return F(sum(ph))-d0
def ap(st,f,dl):
    if f[0]=='E': return expmode(st,f[1],dl)
    n=-dl
    if f[0]=='p':
        if (2*n).denominator!=1 or int(2*n)%2==0: return {}
        r=mode(st,'p',int(2*n))
    else:
        if n.denominator!=1: return {}
        r=mode(st,f[0],int(n))
    c=f[1](n) if len(f)>1 else 1
    return {k:v*c for k,v in r.items() if v*c!=0}
def fieldproduct(st,factors,target):
    target=F(target); out={}
    for s,v in st.items(): _rec({s:v},factors,target,out)
    return out
def _rec(st,fs,target,out):
    for s,v in st.items():
        l=lev(s); f=fs[-1]
        if len(fs)==1:
            for k,w in ap({s:v},f,target-l).items(): add(out,k,w)
            continue
        rest=sum(maxlow(s,g) for g in fs[:-1])
        hi=target-l+rest; lo=-maxlow(s,f)
        dl=lo
        while dl<=hi:
            r=ap({s:v},f,dl)
            if r: _rec(r,fs[:-1],target,out)
            dl+=F(1,2)
def lin(*ts):
    o={}
    for c,d in ts:
        for k,v in d.items(): add(o,k,c*v)
    return o
def levels(st): return sorted({lev(s) for s in st})
# derivative: field of weight h: phi=sum phi_n z^{-n-h}; d phi = sum (-n-h) phi_n z^{-n-h-1}; at |z|=1
dxi=('x',lambda n:-n); deta=('e',lambda n:-n-1)
b=('b',);c=('c',);x=('x',);e=('e',);psi=('p',);J=('J',)
dc=('c',lambda n:1-n)
def E(a): return ('E',a)
def Xm(st,m=0):
    """mode X_m of the picture changer X = c dxi - e^phi G/2 - (d eta b e^{2phi} + d(eta b e^{2phi}))/4"""
    o={}
    for l in levels(st):
        s={k:v for k,v in st.items() if lev(k)==l}; t=l-m
        o=lin((1,o),(1,fieldproduct(s,[c,dxi],t)),(F(-1,2),fieldproduct(s,[E(1),psi,J],t)),
              (F(-1,4),fieldproduct(s,[E(2),deta,b],t)),(F(-(1-m),4),fieldproduct(s,[E(2),e,b],t)))
    return o
def xi0(st): return mode(st,'x',0)
def b0(st): return mode(st,'b',0)
# ---------------------------------------------------------------- 1. states, Q, overall sign
vac={VAC:F(1)}
LAM=fieldproduct(vac,[c,dxi,E(-2)],F(0)); VV=fieldproduct(vac,[c,E(-1),psi],F(0))
XI1=mode(mode(fieldproduct(vac,[dxi,E(-2)],F(1)),'c',0),'c',1)
def Qgh(st):
    """the two terms of Q_B that act on L0=0 states annihilated by the c T part"""
    o={}
    for l in levels(st):
        s={k:v for k,v in st.items() if lev(k)==l}
        o=lin((1,o),(F(-1,2),fieldproduct(s,[e,E(1),psi,J],l)),(F(-1,4),fieldproduct(s,[b,E(2),e,deta],l)))
    return o
assert Xm(LAM)=={VAC:F(1,4)}                                   # X Lambda = 1/4
assert lin((1,Qgh(xi0(LAM))),(1,xi0(Qgh(LAM))))==Xm(LAM)       # {Q,xi_0}=X_0 here, fixes the sign of Q against X
DD=Qgh(XI1); KD=list(DD)[0]; KL=list(LAM)[0]; assert DD[KD]==F(-1,2)
def phiop(k):
    if k=='V': return (lambda s,l:fieldproduct(s,[c,E(-1),psi],l)),1
    if k=='x': return (lambda s,l:fieldproduct(s,[x,c,E(-1),psi],l)),0
    return (lambda s,l:lin((F(1,2),fieldproduct(s,[c,J],l)),(F(-1,4),fieldproduct(s,[e,E(1),psi],l)))),1
def raw(A,key,kin,k1,k2,kout,N,tin=0,tout=0):
    """one-form d tau (phi_2 - phi_1) per level n: coefficients of [l_out'-1/2, 1, l_in'-1/2].  exp(-tau L0 - dtau b0) on every strip.
    tin/tout=1: the part of X_0, xi_0 on that leg due to a tilted frame, dz/z -> dz/z (1+beta z)"""
    O1,p1=phiop(k1); O2,p2=phiop(k2); s2=(-1)**p2; s12=(-1)**(p1+p2)
    A=Xm(A,tin) if kin=='X' else xi0(A) if kin=='x' else A
    lo=F(-tout)
    def po(s): return (Xm(s,-tout) if kout=='X' else mode(s,'x',-tout) if kout=='x' else s).get(key,F(0))
    bA=b0(A); R=[]
    for n in range(-3,N+1):
        s=O1(A,F(n)); a=m=i=F(0)
        if s:
            a=-po(b0(O2(s,lo))); bs=b0(s)
            if bs: m=-s2*po(O2(bs,lo))
        if bA:
            sb=O1(bA,F(n))
            if sb: i=-s12*po(O2(sb,lo))
        R.append((a,m,i))
    return R
k0=list(mode(VV,'c',0))[0]                                     # brane displaced on one edge only: Q -> Q + h c_0 must give h=+phi^2
r_=raw(VV,k0,'','X','X','',6); nrm=mode(VV,'c',0)[k0]
assert [r[1]/nrm for r in r_]==[0,0,0,0]+[F(n,4) for n in range(1,7)]
# -N^2 * sum n q^n/4 = -2 * 1/(4 sinh^2), finite part of the integral -1/2 -> +1
print('1  overall sign and size: one displaced edge gives h = +1.0000 phi^2')
sig={'i':-1,'1':1,'2':-1,'o':1}                                # xi moved from the far left to its leg; makes xi_a - xi_b small-space
T={}
def spec(pr):
    d={'i':'','1':'V','2':'V','o':''}
    for a,k in pr: d[a]=k
    return d['i'],d['1'],d['2'],d['o']
for a,b_ in ('12','i1','i2','1o','2o','io'):
    for tin in ((0,1) if a=='i' else (0,)):
        for tout in ((0,1) if b_=='o' else (0,)): T['z',a+b_,tin,tout]=raw(XI1,KD,*spec([(a,'X'),(b_,'X')]),6,tin,tout)
for a,b_ in itertools.permutations('i12o',2):
    for tout in ((0,1) if 'o' in (a,b_) else (0,)):
        T['g',a+b_,0,tout]=[tuple(sig[a]*v for v in r) for r in raw(LAM,KL,*spec([(a,'x'),(b_,'X')]),6,0,tout)]
# ---------------------------------------------------------------- 2. functionals
mp.mp.dps=30
CL={k:[[mp.mpf(r[j].numerator)/r[j].denominator for r in v] for j in (0,1,2)] for k,v in T.items()}
def gen(cf,q):                                                 # exact sum: coefficients are linear in n from n=2 on (checked)
    a=cf[5]; d=cf[6]-cf[5]; assert all(abs(cf[5+k]-a-k*d)<1e-15 for k in range(5))
    return sum(cf[n+3]*q**n for n in range(-3,2))+q**2*(a/(1-q)+d*q/(1-q)**2)
def FF(kind,pr,q,m,beta):
    tot=mp.mpf(0)
    for (k,p,tin,tout),L_ in CL.items():
        if k==kind and p==pr: tot+=beta**(tin+tout)*(m*gen(L_[0],q)+gen(L_[1],q)+m*gen(L_[2],q))
    return tot
def moves(w):
    """homotopy from the vertex weights to X_Lambda (X_1+X_2)/2, where Lambda is the unit and the charge is uncorrected"""
    d=(w['i1']+w['1o']-w['i2']-w['2o'])/2; h=w['12']/2
    return [('o','i',w['io']),('1','i',d-w['io']/2),('2','i',-d-w['io']/2),('2','1',h),('i','1',-h-w['1o']),('1','2',h),('i','2',-h-w['2o']),
            ('o','1',w['1o']),('o','2',w['2o'])]
class Sec:
    """q2(x)=q^2 and c(x): size and centre of leg 4, others at 0,x,1.  ws,wo: pair weights as functions of x."""
    def __init__(s,q2,cen,ws,wo,flat=False):
        s.dL=lambda x:mp.diff(lambda y:mp.log(q2(y))/2,x) if x<1 else mp.mpf(0)
        s.c,s.ws,s.wo,s.flat=cen,ws,wo,flat
    def same(s,t): x=mp.e**-t; return x,-x*s.dL(x),(0 if s.flat else s.c(x)),s.ws(x)
    def opp(s,t):  x=1/(1+mp.e**t); return -mp.e**-t,-x-x*(1-x)*s.dL(x),(0 if s.flat else (s.c(x)-x)*(1+mp.e**-t)),s.wo(x)
    def dens(s,kind,t):
        r=0
        for sg,(q,m,beta,w) in ((1,s.same(t)),(-1,s.opp(t))):
            if kind=='z': r+=sg*sum(v*FF('z',p,q,m,beta) for p,v in w.items() if v)
            else: r+=sg*sum(v*FF('g',a+b_,q,m,beta) for a,b_,v in moves(w) if v)
        return r
    def val(s,kind):
        """finite part: A e^t -> -A, a/(4 sinh^2(t/2)) -> -a/2"""
        f=lambda t:s.dens(kind,t); big=mp.mpf(34); ep=mp.mpf(10)**-7
        A=mp.nint(f(big)*mp.e**-big*192)/192; a=mp.nint(f(ep)*ep*ep*192)/192
        h=lambda t:f(t)-A*mp.e**t-a/(4*mp.sinh(t/2)**2)
        assert abs(h(mp.mpf(10)**-5))*mp.mpf(10)**-5<1e-4 and abs(h(mp.mpf(20)))<1e-7, 'log left: section not allowed'
        v=mp.quad(h,[mp.mpf(10)**-8,.05,.3,mp.log(2),1.5,3.5,8,22],maxdegree=5)-A-a/2
        return (32 if kind=='z' else -16)*v                    # z: -N^2*2/(-1/2);  g: -N^2*2
# reference independence: any symmetric weights with one changer on Lambda give no correction, whatever the leg length, in a frame centred on the phis
for t in (mp.mpf('.4'),mp.mpf('1.7')):
    for q in (mp.e**-t,-mp.e**-t):
        for m in (mp.mpf('.3'),mp.mpf('-1.1')):
            assert abs(FF('g','oi',q,m,(1+q)/2)-(FF('g','1i',q,m,0)+FF('g','2i',q,m,0))/2)<1e-20
print('2  charge: Lambda with a changer on it is the unit; result independent of the other changer')
# ---------------------------------------------------------------- 3. own sections, uniform cyclic weights 1/6 on all six pairs
U=lambda x:dict.fromkeys(('i1','12','2o','io','i2','1o'),mp.mpf(1)/6)
PP=lambda x:dict(dict.fromkeys(('i1','2o','io','i2','1o'),0),**{'12':mp.mpf(1)})
cen=lambda x:mp.mpf(1)/2+x*(1-x)*(1-2*x)/4
OWN={'I':lambda x:x*(1-x)/min(x,1-x),'II':lambda x:1/mp.mpf(1+x*(1-x))}   # q^2 = x(1-x)/r(x)
def sh(v): return mp.nstr(v,7)
zg=[]
for n,q2 in OWN.items():
    s=Sec(q2,cen,U,U); g,z=s.val('g'),s.val('z'); zg.append(z+2*g); s2=Sec(q2,cen,PP,PP,True); g2,z2=s2.val('g'),s2.val('z')
    print('3  own section %s: cyclic g %s z %s  -g+z/2 %s | both changers on phi: g %s z %s'%(n,sh(g),sh(z),sh(-g+z/2),sh(g2),sh(z2)))
    assert abs(z2+2*g2)<1e-6
assert abs(zg[0]-zg[1])<1e-6                                   # reshaping legs: delta z = -2 delta g (W_LambdaLambda = -W_xi1xi1)
print('   z+2g does not depend on the leg length: %s'%sh(zg[0]))
# ---------------------------------------------------------------- 4. PURE-D1-MEASURE's two sections and weights
q4=mp.mpf(1)/4; Z0=dict.fromkeys(('i1','12','2o','io','i2','1o'),0)
wA=dict(Z0,i2=q4,io=q4,**{'12':q4,'1o':q4}); wB=dict(Z0,i1=q4,i2=q4,**{'1o':q4,'2o':q4}); ws=lambda x:wA if x<.5 else wB; wo=lambda x:wA
S1=Sec(lambda x:1-x+x*x,cen,ws,wo)
S2=Sec(lambda x:(1-x+x*x)*(1+mp.mpf(17)/10*(x*(1-x))**2)**2,lambda x:cen(x)+mp.mpf(23)/10*(x*(1-x))**2*(1-2*x),ws,wo)
for n,s,gt,zt,K,W in (('I',S1,-.40167,-4.59197,.31380,-.42475),('II',S2,-.56263,-4.32720,.20117,-1.35063)):
    g,z=s.val('g'),s.val('z'); print('4  its section %-2s g %s (its %s)   z/2 %s (its %s)   W-12kappa = %.5f, -g+z/2 = %s'%(n,sh(g),gt,sh(z/2),zt,W-12*K,sh(-g+z/2)))
    assert abs(g-gt)<1e-5 and abs(z/2-zt)<1e-5 and abs(W-12*K+g-z/2)<2e-4
# ---------------------------------------------------------------- 5. part 3: changer moved to the retained leg on the two full discs
def psgn(key):  # parity of permutation sorting key list
    return (-1)**sum(1 for a in range(len(key)) for b in range(a+1,len(key)) if key[a]>key[b])
SECT={'c':0,'b':0,'x':1,'e':1,'E':2,'p':3}
def corr(ops,R):
    """ops: list of (type,z[,charge]); R: Ramond psi propagator with one psi zero mode left"""
    od=[o for o in ops if o[0]!='J' and not (o[0]=='E' and (o[2]%1!=0 or o[2]%2==0))]
    s=psgn([SECT[o[0]] for o in od])
    bc=[o for o in od if o[0] in 'cb']; s*=psgn([0 if o[0]=='c' else 1 for o in bc])
    cs=[o[1] for o in bc if o[0]=='c']; bs=[o[1] for o in bc if o[0]=='b']
    if len(cs)-len(bs)!=3: return mp.mpf(0)
    v=mp.mpf(s)
    for a,b in itertools.combinations(cs,2): v*=a-b
    for a,b in itertools.combinations(bs,2): v*=a-b
    for a in cs:
        for b in bs: v/=a-b
    xe=[o for o in od if o[0] in 'xe']
    if sorted(o[0] for o in xe)!=['e','x']: return mp.mpf(0)
    v/=xe[0][1]-xe[1][1]
    Es=[o for o in ops if o[0]=='E']
    if abs(sum(o[2] for o in Es)+2)>1e-9: return mp.mpf(0)
    for a,b in itertools.combinations(Es,2): v*=mp.mpc(a[1]-b[1])**(-a[2]*b[2])
    ps=[o[1] for o in od if o[0]=='p']
    pr=(lambda a,b:(mp.sqrt(a/b)+mp.sqrt(b/a))/2/(a-b)) if R else (lambda a,b:1/(a-b))
    def pf(l):
        if not l: return mp.mpf(1)
        return sum((-1)**(k-1)*pr(l[0],l[k])*pf(l[1:k]+l[k+1:]) for k in range(1,len(l)))
    if R:
        v*=sum((-1)**k*pf(ps[:k]+ps[k+1:])/mp.sqrt(ps[k]) for k in range(len(ps))) if len(ps)%2 else 0
    else: v*=pf(ps) if len(ps)%2==0 else 0
    J=[o[1] for o in ops if o[0]=='J']
    v*={0:lambda:1,2:lambda:1/(J[0]-J[1])**2}.get(len(J),lambda:0)()
    return v
L=mp.mpf(10)**16
def Vop(z,pic,des):
    """list of (coef, ops) ; des: b-descent (strip: factor z)"""
    if pic==-1: return [(1,[('c',z),('E',z,-1),('p',z)])] if not des else [(z,[('E',z,-1),('p',z)])]
    return ([(mp.mpf(1)/2,[('c',z),('J',z)]),(-mp.mpf(1)/4,[('e',z),('E',z,1),('p',z)])] if not des else [(z/2,[('J',z)])])
def Xop(p):
    """X(p) pieces; derivative pieces by a small symmetric difference"""
    h=mp.mpf(10)**-8
    o=[(-mp.mpf(1)/2,[('E',p,1),('p',p),('J',p)])]
    for s in (1,-1):
        o+= [(-s/(2*h)/4,[('E',p,2),('e',p+s*h),('b',p)]), (-s/(2*h)/4,[('E',p+s*h,2),('e',p+s*h),('b',p+s*h)])]
    return o
def mult(lists):
    out=[(mp.mpf(1),[])]
    for l in lists: out=[(a*b,o+q) for a,o in out for b,q in l]
    return out
def omega(disc,z,i,j,pp,px,z4=None):
    """coeffs of ds_1,ds_2,ds_3 in the wall moving the changer from chi_j to the neck (contours pp for xi, px for X), chi_i attached"""
    R=disc=='mu'; qe=-mp.mpf(1)/2 if R else -1
    end=lambda x:[(1,[('c',x),('E',x,qe)])]
    res=[]
    for k in range(3):
        sg=(-1)**k; tot=0
        for xi,c in ((z[j],1),(pp,-1)):
            l=[end(L),[(c,[('x',xi)])]]
            if not R: l.insert(1,Xop(px)); l.insert(2,[(z4/2,[('J',z4)])])
            l+=[Vop(z[m],0 if m==i else -1,m==k) for m in range(3)]+[end(mp.mpf(0))]
            # end states carry a further fermionic spin/twist field: even with e^{-phi/2}; only common signs
            tot+=sum(a*corr(o,R) for a,o in mult(l))
        res.append(sg*tot)
    return res
def ref(disc,zc,z4=None):
    R=disc=='mu'; qe=-mp.mpf(1)/2 if R else -1
    end=lambda x:[('c',x),('E',x,qe)]
    # single chi: pic -1 on mu disc; J/2 J4/2 on w disc.  correlators with xi eta absent: insert trivial pair
    def c0(ops): # add xi eta pair far away
        return corr(ops+[('x',mp.mpf(3)*L),('e',mp.mpf(3)*L+1)],R)*(-1)
    if R: return c0(end(L)+[('c',zc),('E',zc,-1),('p',zc)]+end(mp.mpf(0)))
    return c0(end(L)+[('J',z4)]+[('c',zc),('J',zc)]+end(mp.mpf(0)))*z4/4
def neck(disc,z,i,j,zc,rad,n=8,z4=None):
    """average over contours"""
    out=[mp.mpc(0)]*3
    N2=n if disc=='w' else 1
    for a in range(n):
        for b in range(N2):
            pp=zc+rad*mp.expjpi(2*mp.mpf(a)/n+.03); px=zc+rad*6*mp.expjpi(2*mp.mpf(b)/max(N2,1)+.07)
            o=omega(disc,z,i,j,pp,px,z4)
            out=[u+v/(n*N2) for u,v in zip(out,o)]
    return out

def shift(disc,size,shape,ng=5):
    """kappa(cyclic) - kappa(BI-TEST weights): a quarter of each move, along the edge of the three-chi blob"""
    z4=mp.mpf(4); rf=ref(disc,mp.mpf(1),z4); tot=0
    nodes,wts=zip(*GL); pos=lambda t:(mp.mpf(0),shape(t)*t*size,shape(t)*size)
    for lo,mv in ((0,((0,2),(1,2))),(mp.mpf(.5),((2,0),(1,0)))):
        for x_,w_ in GL:
            t=lo+(x_+1)/4; h=mp.mpf(10)**-9; s=pos(t); ds=[(a-b)/(2*h) for a,b in zip(pos(t+h),pos(t-h))]; z=[mp.e**(u-s[1]) for u in s]
            for i,j in mv: tot+=w_/4*2*sum(mp.re(v/rf)*d for v,d in zip(neck(disc,z,i,j,mp.mpf(1),30*size,z4=z4),ds))
    return tot
import numpy as np
GL=[(mp.mpf(float(a)),mp.mpf(float(b_))) for a,b_ in zip(*np.polynomial.legendre.leggauss(5))]
tg=mp.log(2)-mp.mpf(3)/2; out={}
for disc in ('mu','w'):
    out[disc]=shift(disc,mp.mpf('1e-5'),lambda t:1/mp.sqrt(1-t+t*t)); print('5  %s disc: shift of kappa %s   (log 2 - 3/2 = %s)'%(disc,mp.nstr(out[disc],8),mp.nstr(tg,8)))
    assert abs(out[disc]-tg)<2e-5
print('all checks passed')
