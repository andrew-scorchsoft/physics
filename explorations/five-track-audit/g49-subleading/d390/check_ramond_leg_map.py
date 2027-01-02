#!/usr/bin/env python3
"""Checks for RAMOND-LEG-MAP.md: change of l in theta=psi(1+l phi^2) when the phi-phi-psi-psi blob's changer moves from the phis to the Ramond legs.
Disc only.  One free-field correlator, every sign from operator order; the only input size is <phi phi> = 2 phi^2/(u-v)^2.
Placement C: changer 1/2 on each phi, X_0 on the outgoing strip.  C': changer 1/2 on each Ramond leg, X_0 as before.  One process."""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import itertools, random, mpmath as mp
mp.mp.dps=40
H=mp.mpf(10)**-13
SEC={'c':0,'b':0,'x':1,'e':1,'E':2,'p':3}
def perm(k): return (-1)**sum(1 for a in range(len(k)) for b in range(a+1,len(k)) if k[a]>k[b])
def pf(l,g):
    if not l: return mp.mpf(1)
    return sum((-1)**(k-1)*g(l[0],l[k])*pf(l[1:k]+l[k+1:],g) for k in range(1,len(l)))
# instate (ncs, n): c's at 0 (1 or 2), eta^n e^{(n-1/2)phi}S at 0.  bra at infinity: any L0=0 state, constant factor.
def corr(ops,st,closed=False):
    """closed=False: bra at infinity. closed=True: dilatino probe at z=i (c e^{-phi/2}S) and -i (c e^{-phi}psi~), picture -3/2, UHP"""
    nc,n=st; qin=mp.mpf(n)-mp.mpf(1)/2; Z=mp.mpf(0)
    ins=[('c',Z)]*nc+[('e',Z)]*n+([('O',Z)] if n%2 else [])
    full=ops+ins; od=[o for o in full if o[0]!='J' and not(o[0]=='E' and o[2]%2==0)]
    s=perm([SEC.get(o[0],2) for o in od]); v=mp.mpc(s)
    def boso(pos,neg,extra=()):
        l=list(extra)+[(1 if o[0]==pos else -1,o[1]) for o in full if o[0] in (pos,neg)]; r=mp.mpc(1)
        for (a,x),(b,y) in itertools.combinations(l,2):
            if x==y: continue
            r*=(x-y)**(a*b)
        return r,sum(a for a,_ in l)
    f,k=boso('c','b',((1,1j),(1,-1j)) if closed else ()); v*=f
    if closed and k!=3: return mp.mpf(0)
    f,k=boso('x','e'); v*=f
    if closed and k!=0: return mp.mpf(0)
    Es=[(o[2],o[1]) for o in ops if o[0]=='E']
    for (a,x),(b,y) in itertools.combinations(Es,2): v*=(x-y)**(-a*b)
    for a,x in Es: v*=mp.sqrt(x)**int(-2*a*qin)
    if closed:
        if sum(a for a,_ in Es)+qin-mp.mpf(3)/2!=-2: return mp.mpf(0)
        for a,x in Es: v*=mp.sqrt(x-1j)**int(a)*(x+1j)**a
    ps=[o[1] for o in ops if o[0]=='p']
    if len(ps)%2: return mp.mpf(0)
    r=(lambda x:mp.sqrt(x)/mp.sqrt(x-1j)) if closed else mp.sqrt
    v*=pf(ps,lambda a,b:(r(a)/r(b)+r(b)/r(a))/2/(a-b))
    J=[o[1] for o in ops if o[0]=='J']
    v*=1 if not J else (1/(J[0]-J[1])**2 if len(J)==2 else 0)
    return v
def charge(ops): return sum(o[2] for o in ops if o[0]=='E')
def gh(ops): return sum({'c':1,'b':-1,'e':1,'x':-1}.get(o[0],0) for o in ops)
def xi(ops): return sum({'x':1,'e':-1}.get(o[0],0) for o in ops)
def mult(*ls):
    out=[(mp.mpf(1),[])]
    for l in ls: out=[(a*b,o+q) for a,o in out for b,q in l]
    return out
def V(z,pic,integ):
    if pic==-1: return [(1,([] if integ else [('c',z)])+[('E',z,-1),('p',z)])]
    return [(mp.mpf(1)/2,[('J',z)])] if integ else [(mp.mpf(1)/2,[('c',z),('J',z)]),(-mp.mpf(1)/4,[('e',z),('E',z,1),('p',z)])]
def X(p,only2=False):
    o=[] if only2 else [(s/(2*H),[('c',p),('x',p+s*H)]) for s in (1,-1)]+[(-mp.mpf(1)/2,[('E',p,1),('p',p),('J',p)])]
    for s in (1,-1):
        o+=[(-s/(8*H),[('E',p,2),('e',p+s*H),('b',p)]),(-s/(8*H),[('E',p+s*H,2),('e',p+s*H),('b',p+s*H)])]
    return o
def ev(ls,st,sel,closed=False):
    """sel=(dq, dgh, dxi): charges added to the in state by the operators (bra chooses)"""
    t=mp.mpc(0)
    for a,o in mult(*ls):
        if (charge(o),sum({'c':1,'b':-1}.get(u[0],0) for u in o),xi(o))!=sel: continue
        t+=a*corr(o,st,closed)
    return t
def circ(c,R,N): return [c+R*mp.expjpi(mp.mpf(2*k)/N+mp.mpf('.0137')) for k in range(N)]
import numpy as np
mp.mp.dps=55; random.seed(5); S0=(1,0); Z0=(0,0,0); BIG=mp.mpf(3000)
R_=lambda: mp.mpf(random.randint(3,30))/10
near=lambda a,b,tol=1e-8: abs(a-b)<tol*(1+abs(b))
# ---------------------------------------------------------------- 1. vertex operators, closure of both wall forms
def bulk(A,B,m,p=None):
    """2-form, state psi in and psi out.  out: both changers on the phis; CA/CB: one on A/B, one on the strip; p: one at p, one on the strip"""
    if m=='out': return 8*ev([V(A,0,1),V(B,0,1)],S0,Z0)
    L={'CA':[V(A,0,1),V(B,-1,1)],'CB':[V(A,-1,1),V(B,0,1)],'p':[V(A,-1,1),V(B,-1,1)]}[m]; x=[X(p)] if m=='p' else []
    return 8*sum(ev([X(q)]+x+L,S0,Z0) for q in circ(0,BIG,12))/12
def w1(A,B,i):                                    # out -> C, the changer on phi i stays
    j=(B,A)[i]; r=[]
    for k in (0,1):
        l=[V(A,0 if i==0 else -1,k==0),V(B,0 if i==1 else -1,k==1)]
        r.append((-1)**k*8*(ev([[(1,[('x',j)])]]+l,S0,Z0)-sum(ev([[(1,[('x',q)])]]+l,S0,Z0) for q in circ(0,BIG,12))/12))
    return r
def w2(A,B,j,ps,st=S0):                           # C -> changer at p (averaged over the list ps), taken off phi j
    r=[]
    for k in (0,1):
        xs=[(1,[('x',(A,B)[j])])]+[(-mp.mpf(1)/len(ps),[('x',p)]) for p in ps]
        r.append((-1)**k*8*sum(ev([X(q,True),xs,V(A,-1,k==0),V(B,-1,k==1)],st,Z0) for q in circ(0,BIG,12))/12)
    return r
def d(w,A,B):
    h=mp.mpf(10)**-7; return (w(A+h,B)[1]-w(A-h,B)[1]-w(A,B+h)[0]+w(A,B-h)[0])/(2*h)
worst=0
for s in (1,-1,1,-1):
    A,B,p=s*R_(),R_()+4,mp.mpc(R_(),R_()); f=2/(A-B)**2; b=bulk(A,B,'p',p)
    e=[bulk(A,B,'out')-f,bulk(A,B,'CA'),bulk(A,B,'CB'),b+p*(A+B)/(A*B*(A-B)**2)]+[d(lambda a,c:w1(a,c,i),A,B)+f for i in (0,1)]+[d(lambda a,c:w2(a,c,j,[p]),A,B)-b for j in (0,1)]
    worst=max([worst]+[abs(x) for x in e])
assert worst<1e-10
print('1  size 2/(u-v)^2, and d(wall form) = bulk after - bulk before, both edges, no sign chosen: worst %.0e'%worst)
mp.mp.dps=30
# closed forms.  F=(A+B)/(A-B)^2 (dA/A-dB/B).  n=0: psi; n=1: gamma_0 psi, the conjugate field's state.  n>=2: zero
def tilt(tau,r): return [w/(1-tau*w) for w in circ(0,r,16)]      # leg at 0 with coordinate w=z/(1+tau z)
def cf0(A,B,ps_mean): return (A+B)/2-ps_mean
for s in (1,-1):
    A,B,c,tau=s*R_(),R_()+3,mp.mpf('.6'),mp.mpf('.03'); F=(A+B)/(A-B)**2; r0=min(abs(A),abs(B))/20
    for st,out,inn in ((S0,(A+B)/2-c,(A+B)/2),((1,1),-(A+B)/2,-(A+B)/2-tau*A*B),((1,2),0,0)):
        for ps,val in ((circ(c,mp.mpf(60),16),out),(tilt(tau,r0),inn)):
            x=[(u+v)/2 for u,v in zip(w2(A,B,0,ps,st),w2(A,B,1,ps,st))]; assert near(x[0]*A,F*val) and near(x[1]*B,-F*val)
    x=[(u+v)/2 for u,v in zip(w1(A,B,0),w1(A,B,1))]; assert near(x[0]*A,(A+B)/(A-B)/2) and near(x[1]*B,(A+B)/(A-B)/2)
print('   C->C\' form: F*[(A+B)/2 - c] (outgoing leg), F*(A+B)/2 (incoming leg), F=(A+B)/(A-B)^2 dlog(A/B); no part along the strip length')
# ---------------------------------------------------------------- 2. the cyclic vertex: six orderings, outgoing leg in any slot, phi phi with 1/2!
E4=('0','t','1',None)
def mob(a,b,c):                                   # matrix of a,b,c -> 0,1,infinity (None: infinity)
    if a is None: return mp.matrix([[0,b-c],[1,-c]])
    if b is None: return mp.matrix([[1,-a],[1,-c]])
    if c is None: return mp.matrix([[1,-a],[0,b-a]])
    return mp.matrix([[b-c,-a*(b-c)],[b-a,-c*(b-a)]])
def app(m,z): return m[0,0]/m[1,0] if z is None else (m[0,0]*z+m[0,1])/(m[1,0]*z+m[1,1])
qI=lambda t:mp.sqrt(1-t+t*t); cI=lambda t:mp.mpf(1)/2+t*(1-t)*(1-2*t)/4
qII=lambda t:qI(t)*(1+mp.mpf('1.7')*(t*(1-t))**2); cII=lambda t:cI(t)+mp.mpf('2.3')*(t*(1-t))**2*(1-2*t)
def legmat(j,t,q,c):                              # w_j as a Mobius matrix; slots 0..3 at 0,t,1,infinity
    E=[mp.mpf(0),t,mp.mpf(1),None]; n=[E[(j+i)%4] for i in (1,2,3)]; m=mob(n[0],n[2],E[j]); tj=app(m,n[1])
    return mp.matrix([[0,q(tj)],[1,-c(tj)]])*m
def data(t,so,si,a,b,q,c):
    """flat coordinate Y=1/w_out; psi moved to 0.  Returns A,B, mean of the outgoing circle, tilt of the incoming coordinate"""
    E=[mp.mpf(0),t,mp.mpf(1),None]; mo=legmat(so,t,q,c); Y=mp.matrix([[mo[1,0],mo[1,1]],[mo[0,0],mo[0,1]]]); y0=app(Y,E[si])
    T=mp.matrix([[1,-y0],[0,1]])*Y; wi=legmat(si,t,q,c)*T**-1; return app(T,E[a]),app(T,E[b]),-y0,wi[1,0]/wi[1,1]
def newside(t,a,b): return ({a,b} not in ({0,1},{2,3})) if t<.5 else ({a,b} not in ({1,2},{0,3}))   # C' unless the phis face each other in the near channel
GX,GW=np.polynomial.legendre.leggauss(16)
def integrate(fn,so,q,c,use=None):
    """-(1/2) sum over the 6 orderings of the counter-clockwise integral.  fn(A,B,cm,tau) -> coefficients of dlogA, dlogB; use(t,a,b): where"""
    tot=mp.mpf(0); O=[x for x in itertools.permutations(range(4)) if x[0]==so]; assert len(O)==6
    for g,w in zip(GX,GW):
        for t in ((mp.mpf(float(g))+1)/4,1-(mp.mpf(float(g))+1)/4):
            for _,si,a,b in O:
                if use and not use(t,a,b): continue
                h=mp.mpf(10)**-9; A,B,cm,tau=data(t,so,si,a,b,q,c); A1,B1,*_=data(t+h,so,si,a,b,q,c); A0,B0,*_=data(t-h,so,si,a,b,q,c)
                la,lb=(A1-A0)/(2*h*A),(B1-B0)/(2*h*B); u,v=fn(A,B,cm,tau); tot-=mp.sign(A*B*(lb-la))*(u*la+v*lb)*w/8
    return tot
def dx(val): return lambda A,B,cm,tau:((A+B)/(A-B)**2*val(A,B,cm,tau),-(A+B)/(A-B)**2*val(A,B,cm,tau))
legs=dx(lambda A,B,cm,tau:((A+B)/2-cm)/2+(A+B)/4); conj=dx(lambda A,B,cm,tau:-(A+B)/4-((A+B)/2+tau*A*B)/2)
C_=lambda A,B,cm,tau:((A+B)/(A-B)/2,)*2
def fp_in(q,c):                                   # finite part of the integral of 2/(u-v)^2 inside the blob
    def logrho(phi):                              # blob edge along u-v ~ sin(phi), from leg data with out in slot 3
        s,o=mp.sin(phi+mp.pi/4),mp.cos(phi+mp.pi/4)     # direction (o,s)
        if o*s>0: m=min(abs(o),abs(s))/max(abs(o),abs(s)); return -mp.log(q(m))+mp.log(mp.sqrt(1+m*m))
        t=abs(o)/(abs(o)+abs(s)); return -mp.log(q(t))+mp.log(mp.sqrt(t*t+(1-t)**2))
    r0=logrho(mp.mpf(0)); return -2*mp.pi+2*mp.quad(lambda p:(logrho(p)-r0)/mp.sin(p)**2,[1e-9,mp.pi/4,mp.pi/2,3*mp.pi/4,mp.pi-1e-9])
res={}
for n,q,c in (('I',qI,cI),('II',qII,cII)):
    l0=-fp_in(q,c)/2+integrate(C_,3,q,c); D=[integrate(legs,so,q,c,newside) for so in range(4)]; K=integrate(conj,3,q,c,newside); res[n]=D[3]
    print('2  section %-2s l in C = %.1e;  Delta l = %s, same with the outgoing leg in any slot; conjugate field: %s'%(n,l0,mp.nstr(D[3],10),mp.nstr(K,10)))
    assert abs(l0)<1e-5 and max(abs(x-D[3]) for x in D)<1e-9 and abs(K+D[3])<1e-9
ex=mp.mpf(173)/48-mp.log(2)/2; assert abs(res['I']-ex)<1e-9; print('   section I exactly 173/48 - log(2)/2 = %s'%mp.nstr(ex,10))
one=dx(lambda A,B,cm,tau:(A+B)/2-cm); onec=dx(lambda A,B,cm,tau:-(A+B)/2)
a,b_=integrate(one,3,qI,cI,newside),integrate(onec,3,qI,cI,newside); print('   control, changer on the outgoing leg alone: psi %s, conjugate %s: not opposite, so not a legal (canonical) map'%(mp.nstr(a,8),mp.nstr(b_,8))); assert abs(a+b_)>.1
# exact integrals in section I
import sympy as sp
t,e=sp.symbols('t e',positive=True); cc=sp.Rational(1,2)+t*(1-t)*(1-2*t)/4
P1=sp.integrate(sp.apart(sp.cancel((1+t)*(1+t-cc)/((1-t)**2*t))),t); P2=-t**3/6+t**2/4-sp.Rational(9,8)*t+(sp.log(t)-sp.log(1-t))/4
assert sp.simplify(sp.diff(P2,t)-(1-2*t)*(1-t-cc)/(2*t*(1-t)))==0
one_edge=P1.subs(t,sp.Rational(1,2))-P1.subs(t,e); across=P2.subs(t,1-e)-P2.subs(t,e)
assert sp.simplify(sp.limit(sp.expand_log(one_edge-across,force=True),e,0)-(sp.Rational(173,48)-sp.log(2)/2))==0
print('   one edge 41/16 - log(2)/2 - log(eps)/2; across: minus(-25/24 - log(eps)/2).  The logs cancel only at equal cross-ratio')
# ---------------------------------------------------------------- 3. ends: sewn cubics
def sewn(k,yp,yf):                                # cubic (psi at yp, phi at yf = -+1/2 about the neck) sewn with strength k into a cubic with phi at 1, out at infinity
    f=lambda y:k*y/(1+k*y/2); return f(yp),f(yf)
k=sp.symbols('k',positive=True); h=sp.Rational(1,2)
T=[sp.cancel((max_-min_)/(1-min_)) for max_,min_ in ((sewn(k,h,-h)[0],sewn(k,h,-h)[1]),(sewn(k,-h,h)[1],sewn(k,-h,h)[0]))]
assert sp.simplify(T[0]-T[1])==0 and sp.series((h-sewn(k,-h,h)[0])/(1-sewn(k,-h,h)[0])-h,k,0,2).removeO()==k/4      # centre: 1/2+t/4, as in the section
def neck(kk):                                     # changer on the neck instead (centre 0): both orderings together, per d log k
    r=0
    for yp,yf,s in ((-.5,.5,1),(.5,-.5,-1)):
        g=lambda K:sewn(K,yp,yf); zp,zf=g(kk); A,B=zf-zp,1-zp; hh=kk*1e-6; L=lambda K:np.log(abs((g(K)[1]-g(K)[0])/(1-g(K)[0]))); r+=s*(A+B)/(A-B)**2*((A+B)/2+zp)*(L(kk+hh)-L(kk-hh))/(2e-6)
    return r
v=[neck(x)/x for x in (1e-2,1e-3)]; assert abs(v[0]-v[1])<.05 and abs(v[1])<10
print('3  both orderings of phi,psi are cut at the same cross-ratio (exact in the strip length); beyond the cut they cancel up to %.2f x e^(-length)'%v[1])
# corners: a 0-form has three unintegrated c's, at most one b from X_0, and two c's in the probe: ghost number >= 4, not 3
for s in (1,-1):
    l=[X(mp.mpc(3,4)),[(1,[('x',mp.mpf(s))]),(-1,[('x',mp.mpc(0,2))])],V(mp.mpf(s),-1,0),V(mp.mpf(2),-1,0)]
    assert all(abs(corr(o,S0,True))==0 for _,o in mult(*l) if charge(o)==0)
print('   jump at t=1/2 and every corner: 0-forms vanish by ghost number')
mp.mp.dps=55
for st in (S0,(1,1)):                             # order-phi^2 BRST operator on massless R states: same (zero) in both placements
    for kk in (0,1):
        A,B=mp.mpf('.7'),mp.mpf('1.9'); x=[sum(ev([X(q)]+L+[V(A,i,kk==0),V(B,j,kk==1)],st,(0,1,0)) for q in circ(0,BIG,12))/12 for L,i,j in (([],0,-1),([],-1,0),([X(mp.mpc(3,1))],-1,-1))]; assert max(abs(u) for u in x)<1e-9
print('   order-phi^2 BRST operator: no c_0 element in either placement, so nilpotency at this order does not test Delta l')
# ---------------------------------------------------------------- 4. finite disc: dilatino probe at i in the upper half plane, blob of size delta, all massive states kept
mp.mp.dps=28; nrm=corr([],S0,True); x_,y_=mp.mpf('.03'),mp.mpf('-.05'); assert near(8*ev([V(x_,0,1),V(y_,0,1)],S0,Z0,True)/nrm,2/(x_-y_)**2)
def disc(dl,n=8):
    g1,g2=np.polynomial.legendre.leggauss(n); l=D=mp.mpf(0); Rq=2*mp.sqrt(dl); nq=10
    for g,w in zip(g1,g2):
        for tt in ((mp.mpf(float(g))+1)/4,1-(mp.mpf(float(g))+1)/4):
            for si,a,b in ((0,1,2),(1,0,2),(2,0,1)):      # the other three orderings exchange the two phis: factor 2 x 1/2!
                h_=mp.mpf(10)**-9; A,B,cm,_=data(tt,3,si,a,b,qI,cI); A1,B1,*_=data(tt+h_,3,si,a,b,qI,cI); A0,B0,*_=data(tt-h_,3,si,a,b,qI,cI); dz=((A1-A0)/(2*h_),(B1-B0)/(2*h_))
                s=mp.sign(A*dz[1]-B*dz[0])*w/4*dl/nrm; A,B,cm=A*dl,B*dl,cm*dl; Q=circ(0,Rq,nq); new=newside(tt,a,b)
                ps=circ(cm,mp.sqrt(dl)/3,8)+circ(0,min(abs(A),abs(B))/3,8); xs=[(h2,[('x',z)]) for h2,z in ((mp.mpf(1)/2,A),(mp.mpf(1)/2,B))]+[(-mp.mpf(1)/16,[('x',p)]) for p in ps]
                for k in (0,1):
                    for i in (0,1):
                        L=[V(A,0 if i==0 else -1,k==0),V(B,0 if i==1 else -1,k==1)]
                        l-=s*dz[k]*(-1)**k*4*ev([[(1,[('x',(B,A)[i])])]+[(-mp.mpf(1)/nq,[('x',q)]) for q in Q]]+L,S0,Z0,True)
                    if new: D-=s*dz[k]*(-1)**k*8*sum(ev([X(q,True),xs,V(A,-1,k==0),V(B,-1,k==1)],S0,Z0,True) for q in Q)/nq
    return mp.re(l),mp.re(D)
ins=-fp_in(qI,cI)/2
for dl in ('1e-3','1e-5'):
    l,D=disc(mp.mpf(dl)); print('4  finite disc, blob size %s: l in C = %.1e, l in C\' = %s'%(dl,l+ins,mp.nstr(l+ins+D,9)))
assert abs(l+ins)<1e-5 and abs(D-ex)<1e-5
# ---------------------------------------------------------------- 5. comparison with the annulus (added after the numbers above were saved)
A,B,c,c1=sp.symbols('A B c c1'); F=(A+B)/(A-B)**2; M=(A+B)/2     # section 1's forms; c1=-tilt.  Annulus = 1/2 (16 psi states minus 16 gamma_0 psi states)
r4,r1=8*F*(c-A-B),8*F*(A*B*c1-A-B)                # BLIND-ANNULUS, changer on leg 4 or leg 1
assert sp.simplify(8*F*((M-c)-(-M))+r4)==0 and sp.simplify(8*F*(M-(-M+c1*A*B))+r1)==0
for n,w in (('I',-52.121483),('II',-50.818150)):  # shift of W from check_blind_annulus.py with its cut at 1e-7
    print('5  section %-2s -16 Delta l = %.6f, annulus shift %.6f'%(n,-16*res[n],w)); assert abs(-16*res[n]-w)<1e-4
print('all checks passed')
