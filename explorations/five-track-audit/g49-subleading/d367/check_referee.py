"""Separate referee check of PROOF section 4c.  Built from SWY (C.8)-(C.12) only;
shares no code with check_pairs.py.

At fixed w every other integral (chi, D, K, L, lambda, mu) is an ordinary or
Berezin Gaussian.  So any polynomial insertion, also times log(chi^2) or chi^-2,
is done exactly by Wick's theorem at each w, with D integrated over its Gaussian
(D=F included), and only the four real numbers w remain for quadrature.
"""
import os; os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from math import factorial, gamma, pi, sqrt
from scipy.special import digamma
def ok(n,c):
    print(('PASS ' if c else 'FAIL ')+n); assert c

# ---- superalgebra: {(sorted even names tuple, odd names tuple in order): coeff}
ODD=['et','z1','z2','z3','T3','T3d','T4','T4d','mI','mId','mJ','mJd','mK','mKd','mL','mLd']
OI={n:i for i,n in enumerate(ODD)}
class P(dict):
    def __add__(s,o):
        r=P(s)
        for k,v in o.items(): r[k]=r.get(k,0)+v
        return r.clean()
    def clean(s): return P({k:v for k,v in s.items() if np.any(np.abs(v)>1e-13)})
    def __neg__(s): return s*(-1)
    def __sub__(s,o): return s+(-o)
    def __rmul__(s,o): return s*o
    def __mul__(s,o):
        if not isinstance(o,P): return P({k:v*o for k,v in s.items()}).clean()
        r=P()
        for (e1,o1),a in s.items():
            for (e2,o2),b in o.items():
                if set(o1)&set(o2): continue
                l=[OI[x] for x in o1+o2]; sg=1
                for i in range(len(l)):
                    for j in range(i+1,len(l)): 
                        if l[i]>l[j]: sg=-sg
                k=(tuple(sorted(e1+e2)),tuple(ODD[i] for i in sorted(l)))
                r[k]=r.get(k,0)+sg*a*b
        return r.clean()
def G(n): return P({((),(n,)):1.}) if n in OI else P({((n,),()):1.})
def one(c=1.): return P({((),()):c})
f,fb,B3,B3d,B4,B4d,I,Id,J,Jd,K,Kd,L,Ld=map(G,'f fb B3 B3d B4 B4d I Id J Jd K Kd L Ld'.split())
H=[G('H1'),G('H2'),G('H3')]; z=[G('z1'),G('z2'),G('z3')]; F=[G('F1'),G('F2'),G('F3')]
et,T3,T3d,T4,T4d,mI,mId,mJ,mJd,mK,mKd,mL,mLd=map(G,'et T3 T3d T4 T4d mI mId mJ mJd mK mKd mL mLd'.split())
h=f*fb+B3*B3d+B4*B4d
RULE={'fb':et,'B3':T3,'B3d':T3d,'B4':T4,'B4d':T4d,'I':mI,'Id':mId,'J':mJ,'Jd':mJd,
 'mI':f*I,'mId':-(f*Id),'mJd':f*Jd,'mJ':-(f*J),'mK':K,'mKd':Kd,'mL':L,'mLd':Ld,
 'K':f*mK,'Kd':-(f*mKd),'Ld':f*mLd,'L':-(f*mL),'z1':H[0],'z2':H[1],'z3':H[2]}
def der(rule,x):
    r=P()
    for (e,o),c in x.items():
        for i,g in enumerate(e):
            if g in rule: r=r+rule[g]*P({(e[:i]+e[i+1:],o):c})
        for i,g in enumerate(o):
            if g in rule: r=r+P({(e,o[:i]):c*(-1)**i})*rule[g]*P({((),o[i+1:]):1.})
    return r
qh=der(RULE,h); IH,LG=G('IH'),G('LG')              # IH=1/chi^2, LG=log chi^2
RULE['LG']=qh*IH; RULE['IH']=-(IH*IH*qh)
Q=lambda x: der(RULE,x)
KR={'et':fb,'T3':B3,'T3d':B3d,'T4':B4,'T4d':B4d,'mI':I,'mId':Id,'mJ':J,'mJd':Jd,'K':mK,'Kd':mKd,'L':mL,'Ld':mLd,'H1':z[0],'H2':z[1],'H3':z[2]}

# ---- 1. SWY (C.8)-(C.12) at k=1, x and theta stripped, F = -(constant added to E)
EC,ECd=I*J,Jd*Id; ER=I*Id-Jd*J
E=[(EC+ECd)*.5j,(EC-ECd)*.5,ER*(-.5j)]
EK,EKd=B3*I-B4d*Jd,B3d*Id-B4*J; ELd,EL=B4*I+B3d*Jd,B4d*Id+B3*J
hf=-.5
cE=hf*(mKd*EK+mL*ELd+mK*EKd+mLd*EL); cH=hf*(mKd*K+mL*Ld+mK*Kd+mLd*L); FF=P()
for i in range(3): cE=cE+z[i]*(E[i]-F[i]); cH=cH+z[i]*H[i]; FF=FF+F[i]*F[i]
base=-2*cE+cH-.5*(mId*fb*I+mJ*fb*Jd-mI*Id*fb-mJd*J*fb)
S=Q(base)+FF                                        # weight exp(-S/g); S contains D^2 with D=H+F
ok('leading density: Q S = 0 off shell, flux, K, L and D-Gaussian included; S = Q(..)+F.F',not Q(S))
rr=I*Id+J*Jd
SB=P({k:v for k,v in S.items() if not k[1]})
want=h*rr-(K-EK)*(Kd-EKd)-(Ld-ELd)*(L-EL)
for i in range(3): want=want+(H[i]+F[i])*(H[i]+F[i])-2*H[i]*E[i]
ok('bosonic action = D^2 - 2(D-F).E + chi^2 wbar w - |K-E_K|^2 - |L-E_L|^2, i.e. (2.26)',not (SB-want))
W2=P()
for i in range(3): W2=W2+E[i]*E[i]
ok('E.E = -(wbar w)^2/4 (quartic of (2.26))',not (W2+.25*rr*rr))

# ---- charges, weights and the growth index
CH={'f':2,'fb':-2,'et':-1,'z1':-1,'z2':-1,'z3':-1,'T3':1,'T3d':1,'T4':1,'T4d':1,'mI':1,'mId':1,'mJ':1,'mJd':1,'mK':-1,'mKd':-1,'mL':-1,'mLd':-1}
U1={'I':1,'mI':1,'Jd':1,'mJd':1,'K':1,'mK':1,'Ld':1,'mLd':1,'Id':-1,'mId':-1,'J':-1,'mJ':-1,'Kd':-1,'mKd':-1,'L':-1,'mL':-1}
WT={**{n:1 for n in 'f fb B3 B3d B4 B4d'.split()},**{n:1.5 for n in ODD[:8]},**{n:-.5 for n in ODD[8:]},**{n:-1 for n in 'I Id J Jd'.split()},**{n:2 for n in 'H1 H2 H3 F1 F2 F3'.split()},'IH':-2}
def vals(t,x): return {sum(t.get(n,0) for n in e+o) for e,o in x}
# generators of the diagonal SU(2) on the doublets (I,Jd), (B3,-B4d)~(B4,B3d): fixed by demanding covariance of E
sg=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
def doublet(a,b,A,B,m):   # (a,b) -> i m (a,b);  conjugates (A,B)
    X=[G(a),G(b)]; Y=[G(A),G(B)]; r={}
    for n,i in ((a,0),(b,1)): r[n]=1j*m[i,0]*X[0]+1j*m[i,1]*X[1]
    for n,i in ((A,0),(B,1)): r[n]=-1j*np.conj(m[i,0])*Y[0]-1j*np.conj(m[i,1])*Y[1]
    return r
def gen(m):
    r={}
    for q in (('I','Jd','Id','J'),('mI','mJd','mId','mJ')): r.update(doublet(*q,m))
    # E_K=B3 I-B4d Jd and E_L=B4 I+B3d Jd must be singlets: (B3d,-B4), (B4d,B3) are doublets
    for q in (('B3d','B4','B3','B4d'),('T3d','T4','T3','T4d')):
        s=np.diag([1,-1]); r.update(doublet(*q,s@m@s))
    e0=[der_even(r,E[i]) for i in range(3)]
    R=np.zeros((3,3),complex)                       # dE_i = R_ij E_j
    keys=sorted({k for e in E for k in e}); A=np.array([[e.get(k,0) for e in E] for k in keys])
    for i in range(3): R[i]=np.linalg.lstsq(A,np.array([e0[i].get(k,0) for k in keys]),rcond=None)[0]
    for v in ('H','z','F'):
        for i in range(3): r[v+str(i+1)]=sum((R[i,j]*G(v+str(j+1)) for j in range(3)),P())
    return r
def der_even(rule,x):
    r=P()
    for (e,o),c in x.items():
        for i,g in enumerate(e):
            if g in rule: r=r+rule[g]*P({(e[:i]+e[i+1:],o):c})
        for i,g in enumerate(o):
            if g in rule: r=r+P({(e,o[:i]):c})*rule[g]*P({((),o[i+1:]):1.})
    return r
SU2=[gen(m) for m in sg]
def symmetric(x): return vals(CH,x)=={0} and vals(U1,x)=={0} and all(not der_even(g,x) for g in SU2)
ok('S is neutral under the X9-X10 rotation and gauge U(1), and a scalar of the diagonal SU(2)',symmetric(S))
ok('the diagonal SU(2) and the rotation charge commute with Q on all generators',
   all(not (der_even(g,RULE[n])-(Q(g[n]) if n in g else P())) for g in SU2 for n in RULE if n not in('IH','LG')) and
   all(vals(CH,RULE[n])=={CH.get(n,0)+1} for n in RULE if n not in('IH','LG')))
ok('K commutes with the diagonal SU(2) and lowers the charge by one',
   all(not (der_even(g,KR[n])-(der(KR,g[n]) if n in g else P())) for g in SU2 for n in KR) and all(vals(CH,KR[n])=={CH.get(n,0)-1} for n in KR))
ok('Berezin/Lebesgue measure neutral',sum(CH.get(n,0) for n in ODD)==0)

# ---- 2. Gaussian integration at fixed w
def grid(g,nr=40,nc=14,na=14):
    u,wu=np.polynomial.legendre.leggauss(nr); u=(u+1)/2; wu=wu/2; Rm=12*sqrt(g)
    r=Rm*u**3; wr=Rm*3*u**2*wu
    c,wc=np.polynomial.legendre.leggauss(nc); a=2*pi*np.arange(na)/na
    r,c_,a_=np.meshgrid(r,c,a,indexing='ij'); w=wr[:,None,None]*wc[None,:,None]*(2*pi/na)*np.ones_like(r)
    return r.ravel(),c_.ravel(),a_.ravel(),w.ravel()
def integrate(V,Fv,g):
    """int d^4w dchi dD dK dlambda dmu e^{-S/g} V, up to one constant.  V maps g to a P."""
    r,c,a,w=grid(g); Fv=np.asarray(Fv,complex)
    val={'I':np.sqrt(r*(1+c)/2)+0j,'Jd':np.sqrt(r*(1-c)/2)*np.exp(1j*a)}
    val['Id'],val['J']=val['I'].conj(),val['Jd'].conj()
    for i in range(3): val['F%d'%(i+1)]=np.full(len(r),Fv[i])
    BAR='f fb B3 B3d B4 B4d H1 H2 H3 K Kd L Ld IH LG'.split()
    def num(x):   # evaluate w and F
        t={}
        for (e,o),cf in x.items():
            v=cf*np.ones(len(r),complex); k=[]
            for n in e:
                if n in val: v=v*val[n]
                else: k.append(n)
            kk=(tuple(k),o); t[kk]=t.get(kk,0)+v
        return t
    En=[sum(num(E[i]).values()) for i in range(3)]
    # fermion matrix: S_F = 1/2 psi M psi, M = M0(w) + X(chi) with X in the mu-mu block
    M0=np.zeros((len(r),16,16),complex); X={}
    for (e,o),v in num(P({k:v for k,v in S.items() if k[1]})).items():
        i,j=OI[o[0]],OI[o[1]]
        if e==(): M0[:,i,j]+=v; M0[:,j,i]-=v
        else:
            assert len(e)==1 and i>=8 and j>=8
            m=X.setdefault(e[0],np.zeros((len(r),16,16),complex)); m[:,i,j]+=v; m[:,j,i]-=v
    det=np.linalg.det(M0); assert np.allclose(det/r**8,det[0]/r[0]**8)     # Pf ~ r^4
    P0=np.linalg.inv(M0); prop={(): g*P0}
    for n,m in X.items(): prop[(n,)]=-g*P0@m@P0
    def wick(o):          # fermion string -> polynomial in chi with node arrays
        if not o: return {():1.}
        if len(o)%2: return {}
        res={}
        for j in range(1,len(o)):
            rest=wick(o[1:j]+o[j+1:])
            for n,p in prop.items():
                pv=p[:,OI[o[0]],OI[o[j]]]*(-1)**(j-1)
                if np.abs(pv).max()<1e-13: continue
                for k,v in rest.items(): kk=k+n; res[kk]=res.get(kk,0)+pv*v
        return res
    sub={'K':EK,'Kd':EKd,'L':EL,'Ld':ELd}
    def mom(e):           # bosonic moment
        cnt={n:e.count(n) for n in BAR}
        v=np.ones(len(r),complex); n2=0
        for x,y in (('f','fb'),('B3','B3d'),('B4','B4d')):
            if cnt[x]!=cnt[y]: return 0
            v=v*factorial(cnt[x])*(g/r)**cnt[x]; n2+=cnt[x]
        j=cnt['IH']
        if j: v=v*gamma(n2+3-j)/gamma(n2+3)*(r/g)**j
        assert cnt['LG']<2
        if cnt['LG']: v=v*(digamma(n2+3-j)-np.log(r/g))
        for i in range(3):
            m=En[i]-Fv[i]; p=cnt['H%d'%(i+1)]; a0,a1=1.,m
            if p==0: continue
            for q in range(1,p): a0,a1=a1,m*a1+q*g/2*a0
            v=v*a1
        for x,y in (('dK','dKd'),('dL','dLd')):
            if e.count(x)!=e.count(y): return 0
            v=v*factorial(e.count(x))*(-g)**e.count(x)
        return v
    V=V(g)
    for n,x in sub.items():               # K = E_K + dK
        out=P()
        for (e,o),cf in V.items():
            t=P({(tuple(y for y in e if y!=n),o):cf})
            for _ in range(e.count(n)): t=t*(x+G('d'+n))
            out=out+t
        V=out
    tot=0; absl=0
    for (e,o),v in num(V).items():
        t=0
        for k,p in wick(o).items(): t=t+v*p*mom(e+k)
        tot=tot+t; absl=absl+np.abs(t)
    # after D: exp[(E.E - 2 F.E)/g];   F.F cancels between D^2 and the square
    ex=np.exp((-r*r/4-2*sum(Fv[i]*En[i] for i in range(3)))/g)
    dens=w*r**2*ex*tot
    return dens.sum(),(w*r**2*np.abs(ex)*absl).sum()      # value, and size with every term made positive
g=.37; F0=np.array([.31,-.22,.4])
z0=integrate(lambda g:one(),0*F0,g)[0]
for Fv in (F0,1j*F0):
    I0=integrate(lambda g:one(),Fv,g)[0]
    ok('leading integral = exp(-F.F/g), F %s'%('real' if Fv is F0 else 'imaginary'),abs(I0/z0-np.exp(-(Fv@Fv)/g))<1e-9)

dot=lambda a,b: sum((a[i]*b[i] for i in range(3)),P())
cross=lambda a,b:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def report(name,Psi,wt=1.5,Fs=(F0,1j*F0,0*F0),zero=True,sym=True):
    V=lambda g:Q(Psi(g))
    P1=Psi(1.); V1=V(1.)
    if sym: assert symmetric(V1)
    assert not Q(V1) or max(abs(v) for v in Q(V1).values())<1e-9
    out=[]
    for Fv in Fs:
        s,a_=integrate(V,Fv,g); a=max(a_,a if out else 1e-30); out.append(s/z0); rel=abs(s)/a
        if zero: assert rel<2e-7,(name,rel,s,a)
    print("   %-46s"%name,np.round(out,8),"(sum of |terms| %.3g, ratio %.0e)"%(a/abs(z0),max(abs(x*z0) for x in out)/a))
    return out

print('--- 3. closed insertions, g^0 or with a factor F: integral with D smeared, F real, imaginary, 0')
report('Q[phi phib z.E/g]  (w, mu, D)',lambda g:f*fb*dot(z,E)*(1/g))
report('Q[phib chi^2 (w^dag mu) F.E/g^2]',lambda g:fb*h*(Id*mI+J*mJd)*dot(F,E)*(1/g**2))
report('Q[phib chi^2 w^dag mu/g]',lambda g:fb*h*(Id*mI+J*mJd)*(1/g))
report('Q[phi phib mu_K^dag K + (L)]/g',lambda g:f*fb*(mKd*K+mL*Ld)*(1/g))
report('Q[phi phib z.E log chi^2/g]',lambda g:f*fb*dot(z,E)*LG*(1/g))
report('Q[phi phib F.z/g] (the PROOF example, smeared)',lambda g:f*fb*dot(F,z)*(1/g))
s,a=integrate(lambda g:h*rr*0+f*fb,F0,g); ok('control: bare phi phibar is not zero',abs(s/z0)>1e-2)
s,a=integrate(lambda g:f*fb*dot(H,E)*(1/g),F0,g); ok('control: first insertion without its fermion partners is not zero',abs(s)/a>1e-3)

print('--- 4. the counterexample: V_A = Q[phi z1 z2 z3]/g')
PA=lambda g:f*z[0]*z[1]*z[2]*(1/g)
VA=Q(PA(1.)); print('   V_A g =',{k:v for k,v in VA.items()})
ok('V_A: gauge invariant, neutral, SU(2) scalar, closed, linear in chi, weight 2 after 1/g',
   symmetric(VA) and not Q(VA) and vals(WT,VA)=={6} and max(sum(n in('f','fb','B3','B3d','B4','B4d') for n in e) for e,o in VA)==1)
ok('the homotopy of 4c returns the same Psi',not (der(KR,VA)*(1/3)-PA(1.)))
o=report('V_A',PA,zero=False)
ok('int rho0 V_A is NOT zero and does not depend on F',abs(o[0])>1e-2 and max(abs(o[0]-x) for x in o)<1e-8)
vs=[]
for gg in (.1,.4,1.6):
    vs.append(integrate(lambda g:Q(PA(g)),0*F0,gg)[0]/integrate(lambda g:one(),0*F0,gg)[0]/sqrt(gg))
print('   int V_A / (Z(0) sqrt g) =',np.round(vs,8)); ok('it is exactly relative order sqrt g',np.ptp(np.abs(vs))<1e-7)
o2=report('(F.F/g)^2 V_A',lambda g:PA(g)*FF*FF*(1/g**2),zero=False)
ok('with (F.F/g)^2 the quartic response moves',abs(o2[0]-o[0]*(F0@F0/g)**2)<1e-8 and abs(o2[0])>1e-3)
dE=[]                                               # B^dag sigma Theta as a vector: polarise E on (B3d,-B4)
for e in E:
    m={'I':B3d,'Jd':-B4,'Id':B3,'J':-B4d}; q=P()
    for (ev,od),c in e.items(): q=q+c*(m[ev[0]]*m[ev[1]])
    dE.append(q)
BT=[Q(e) for e in dE]
tt=[]                                               # Theta^dag sigma^c Theta
for e in E:
    m={'I':T3d,'Jd':-T4,'Id':T3,'J':-T4d}; q=P()
    for (ev,od),c in e.items():
        x,y=sorted(ev,key=lambda n:n in('I','Jd')); q=q+c*(m[y]*m[x])
    tt.append(q)
BB=B3*T3d+B3d*T3+B4*T4d+B4d*T4
for n,Ps in (('Q[phib z.(Th^dag s Th)]/g',fb*dot(z,tt)),('Q[eta z.(B^dag s Th)]/g',et*dot(z,BT)),('Q[phib chi^2 (B.Th)]/g',fb*h*BB),('Q[eta chi^4]/g',et*h*h)):
    o=report(n,lambda g:Ps*(1/g),zero=False)
    ok('  F independent, as the corrected statement says',max(abs(o[0]-x) for x in o)<1e-7)
# the same V_A at fixed D-F, with the superspace code of check_pairs.py instead of this file's Wick code
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import check_pairs as cp
def fixed(xi):
    s0=np.linalg.norm(xi); L_=[cp.lin(cp.Z[c]) for c in range(3)]; tot=0; size=0
    zz=xi[0]*cp.gm(L_[1],L_[2])+xi[1]*cp.gm(L_[2],L_[0])+xi[2]*cp.gm(L_[0],L_[1])
    for x,wx in zip(cp.gx,cp.gw):
        a=(x+1)*pi/4; hh=s0*np.tan(a); jac=pi/4*s0/np.cos(a)**2*wx
        for pt,wt in zip(cp.P,cp.Wt):
            ch=np.sqrt(hh)*pt; t=pi**3*hh*hh/2*jac*wt*(ch@cp.p)*cp.gm(zz,cp.T(ch,xi))[cp.top]; tot+=t; size+=abs(t)
    return tot,size
fx=[fixed(np.array(x)) for x in ([.7,-.4,.5],[1.4,-.8,1.],[.2,.9,-.1],[.02,-.01,.03])]
print('   V_A at four fixed values of D-F:',np.round([x[0] for x in fx],6))
ok('V_A at fixed D-F is one nonzero constant, down to small D-F',abs(fx[0][0])>1e-3*fx[0][1] and max(abs(x[0]-fx[0][0]) for x in fx)<1e-5*abs(fx[0][0]))

print('--- 5. flux through small |w| (= large chi): index tau gives |w|^(6-tau)')
TAU={**WT,**{n:0 for n in 'H1 H2 H3 F1 F2 F3'.split()}}
def index(Psi): return max(vals(TAU,Psi))+.5
for n,Ps in (('Q[phi phib z.E/g]',f*fb*dot(z,E)),('Q[phi phib F.z/g]',f*fb*dot(F,z)),('V_A',PA(1.))):
    print('   %-22s surface <= R^%g'%(n,index(Ps)-6))
ok('without negative powers of g the bound is R^-4; V_A sits at R^0',index(f*fb*dot(z,E))==2 and index(PA(1.))==6)

print('--- 6. closed insertions that break exactly one hypothesis')
DD=[H[i]+F[i] for i in range(3)]
s=integrate(lambda g:dot(DD,DD)*(1/sqrt(g)),1j*F0,g)[0]; e=np.exp((F0@F0)/g)*z0
ok('D.D/sqrt g (non-integer power of g): closed, value F.F/sqrt g',not Q(dot(DD,DD)) and abs(s/e+(F0@F0)/sqrt(g))<1e-8)
o=[integrate(lambda g:Q(f*fb*h*h*dot(z,F)*(1/g**2)),x,g) for x in (F0,)]
ok('Q[phi phib chi^4 F.z]/g^2 (growth chi^6 and g^-2): F-dependent and not zero',abs(o[0][0]/z0)>1e-2)
print('ALL PASS')
