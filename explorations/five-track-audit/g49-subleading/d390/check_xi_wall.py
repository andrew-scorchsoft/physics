"""D390 xi^1 wall: explicit ghost/spin correlators, sign-tracked. No section independence used as input."""
import sympy as sp, mpmath as mp, random
y,p,Z,x0,z,u,v=sp.symbols('y p Z x0 z u v')
Q=sp.Rational
def par(f): return {'c':1,'b':1,'x':1,'n':1,'f':f[2]%2 if f[0]=='f' else 0,'D':1,'M':0}[f[0]]
SEC={'c':0,'b':0,'x':1,'n':1,'f':2,'D':3,'M':4}
def corr(fl):
    """ordered product of c,b,xi(x),eta(n),e^{q phi}(f),Delta S(D, odd),raised matter spin-twist(M, even).
    SWY OPE signs; xi zero mode soaked by one extra xi(x0)."""
    l=[('x',x0)]+list(fl); s=1
    for i in range(len(l)):
        for j in range(len(l)-1-i):
            if SEC[l[j][0]]>SEC[l[j+1][0]]:
                if par(l[j]) and par(l[j+1]): s=-s
                l[j],l[j+1]=l[j+1],l[j]
    g=lambda t:[f for f in l if f[0] in t]
    bc,xn,ph,D,M=g('bc'),g('xn'),g('f'),g('D'),g('M')
    n=lambda L,a:sum(1 if f[0]==a else -1 for f in L)
    if n(bc,'c')!=3 or n(xn,'x')!=1 or sum(f[2] for f in ph)!=-2 or len(D)%2 or len(M)%2: return sp.S(0)
    r=sp.Integer(s)
    for L in (bc,xn):
        for i in range(len(L)):
            for j in range(i+1,len(L)): r*=(L[i][1]-L[j][1])**(1 if L[i][0]==L[j][0] else -1)
    for i in range(len(ph)):
        for j in range(i+1,len(ph)): r*=(ph[i][1]-ph[j][1])**(-ph[i][2]*ph[j][2])
    if D: r*=-1/(D[0][1]-D[1][1])
    if M: r*=1/(M[0][1]-M[1][1])**2
    return r
# An operator is a list of (coeff, fields, splitting variables to differentiate at 0)
_n=[0]
def eps():
    _n[0]+=1; return sp.Symbol('e%d'%_n[0])
def E(a):                         # xi^1 state  c dc e^{-2phi} d xi
    e,f=eps(),eps(); return [(1,[('c',a),('c',a+e),('f',a,-2),('x',a+f)],[e,f])]
def Y(a):                         # gauge parameter / xi^2 state  c e^{-2phi} d xi
    f=eps(); return [(1,[('c',a),('f',a,-2),('x',a+f)],[f])]
def A(a): return [(1,[('c',a),('n',a)],[])]                       # c eta  (xi_1 state)
def Ys(a):
    e=eps(); return [(1,[('c',a),('c',a+e),('n',a)],[e])]          # dual of Y
def w(a): return [(1,[('c',a),('f',a,-1),('D',a)],[])]             # picture -1 mixed leg
def Wg(a): return [(-Q(1,4),[('n',a),('f',a,1),('D',a)],[])]       # ghost branch of X0 w, SWY (B.3)
def Wm(a): return [(1,[('c',a),('M',a)],[])]                       # matter branch, norm kept separate
def xi(a): return [(1,[('x',a)],[])]
def X(a):                         # ghost part of the PCO, SWY App. A (picture-changing operator)
    e,f,g=eps(),eps(),eps()
    return [(1,[('c',a),('x',a+e)],[e]),
            (-Q(1,4),[('f',a,2),('n',a+f),('b',a)],[f]),
            (-Q(1,4),[('f',a+g,2),('n',a+g),('b',a+g)],[g])]
def b(a): return [(1,[('b',a)],[])]
def C(*ops):
    tot=sp.S(0)
    def rec(i,co,fl,ev):
        nonlocal tot
        if i==len(ops):
            r=corr(fl)
            if r==0: return
            for e in ev: r=sp.diff(r,e).subs(e,0)
            tot+=co*r; return
        for (k,f,d) in ops[i]: rec(i+1,co*k,fl+f,ev+d)
    rec(0,sp.S(1),[],[])
    return sp.factor(sp.simplify(tot))
inf=lambda r: sp.factor(sp.limit(r,Z,sp.oo))
def legs(ops,pts):
    """B = -(da oint_0 z b + d(tau+a') oint_big z b); w sits at z=1, origin of the strip. returns (coef da, coef d(tau+a'))"""
    f=sp.factor(z*C(b(z),*ops)); R=lambda q: sp.simplify(sp.residue(f,z,q))
    c0=R(0); cb=sp.simplify(c0+sum(R(q) for q in pts if q!=0))
    return inf(-c0),inf(-cb)
ok=lambda a,b_=0: sp.simplify(a-b_)==0
G=(y+1)/(y-1)                                   # coth(tau/2), y=e^tau
print('--- 1. cubic: picture changer on w versus on w-dagger')
ga=inf(C(E(0),Wg(1),w(Z))); gb=inf(C(E(0),w(1),Wg(Z)))
print('{xi,W,w+}=',ga,' {xi,w,W+}=',gb); assert ok(ga,-gb) and abs(ga)==Q(1,4)
print('--- xi xi w w+ : horizontal form, both legs raised')
ca,cb=legs([E(0),Wg(1),Wg(y),E(Z)],[0,1,y])
print('da:',ca,' d(tau+a\'):',cb); assert ok(ca,cb) and ok(ca**2,(G/16)**2)
s_att=sp.simplify(ca/(G/16)); print('   = ',s_att,'* coth/16 * dS,  S=a+tau+a\'')
print('--- vertical walls of xi xi w w+ vanish (phi charge)')
for o in ([E(0),xi(p),w(1),Wg(y),E(Z)],[E(0),xi(p),w(1),Wm(y),E(Z)],[E(0),xi(p),X(u),w(1),w(y),E(Z)]):
    assert C(b(z),*o)==0 and C(*o)==0
# exceptional channel {xi,xi,xi} with any single PCO, and {xi,xi,X0 xi}
assert C(E(0),X(p),E(1),E(Z))==0 and C(b(z),E(0),X(p),E(1),E(Z))==0
print('    and {xi,xi,xi}=0, so the w w+ -> xi^1 exchange is zero')
print('--- 3. chart 2: w+ raised, X(p) on the strip')
c2a,c2b=legs([E(0),w(1),X(p),Wg(y),E(Z)],[0,1,p,y])
print('da:',sp.apart(c2a,p),'\nd(tau+a\'):',sp.apart(c2b,p))
V1s=inf(C(A(0),xi(p),w(1),Wg(y),Y(Z))-C(A(0),xi(1+u),w(1),Wg(y),Y(Z)).subs(u,0))
V2s=inf(C(Y(0),xi(p),w(1),Wg(y),A(Z))-C(Y(0),xi(1+u),w(1),Wg(y),A(Z)).subs(u,0))
V1=y/(y-1)+y/(p*(p-y)); V2=1/(y-1)+p**2/(p-y)
k1=sp.simplify(V1s/V1); k2=sp.simplify(V2s/V2); print('wall {A,Y}:',k1,'* V1 ; {Y,A}:',k2,'* V2'); assert abs(k1)==abs(k2)==Q(1,4)
d1=sp.simplify((c2b-cb)*16*s_att/V1); d2=sp.simplify((c2a-ca)*16*s_att/V2)
print('chart2-chart1, units coth/16: d(tau+a\'):',d1,'V1   da:',d2,'V2'); assert ok(d1,-2) and ok(d2,-2)
# seam limit 1<<p<<y : integrand flips sign, as the cubic does
L=lambda f: sp.limit(sp.limit(f,y,sp.oo),p,sp.oo)
assert L(sp.simplify(c2b*16*s_att))==-1
print('   mixed seam: both-raised +1, seam chart',L(sp.simplify(c2b*16*s_att)),'in units of G/16')
print('--- ghost pair: horizontal forms and walls')
# position modulus: b contour around w+ at y (vector field y)
def pos(ops): return inf(sp.residue(sp.factor(C(b(z),*ops)),z,y)*y)
Iay=pos([A(0),Wm(1),Wm(y),Y(Z)]); Iya=pos([Y(0),Wm(1),Wm(y),A(Z)])
print('{A,Y}:',Iay,' {Y,A}:',Iya); assert ok(Iay,-Iya) and ok(Iay**2,(y/(y-1)**2)**2)
I=y/(y-1)**2                                    # 1/(4 sinh^2)
D=lambda f: y*sp.diff(f,y)
assert ok(D(G),-2*I) and ok(V1+V2-G, y/(p*(p-y))+p**2/(p-y)) 
assert ok(D(y/(y-1)),-I) and ok(D(1/(y-1)),-I)
assert sp.limit(sp.limit(V1,y,sp.oo),p,sp.oo)==1     # mixed seam, {A,Y}
# X_0 on the internal mixed leg: contour average over 1<|p|<y (residues inside, at p=0)
av=[sp.simplify(sp.residue(V/p,p,0)) for V in (V1,V2)]
assert ok(av[0]+av[1]-G,-1/y)                    # wall sum = coth(tau/2)-e^-tau
print('   V1 -> 1, V2 -> 0 at the mixed seam; finite parts -1/2-1/2, +1 from the wall: classical ghost vertex N=0')
print('--- gauge-parameter element {Y,Y*}')
F2=legs([Y(0),xi(p),w(1),Wg(y),Ys(Z)],[1]); F1=legs([Ys(0),xi(p),w(1),Wg(y),Y(Z)],[0,1])
F2r=legs([Y(0),xi(1+u),w(1),Wg(y),Ys(Z)],[1]); F1r=legs([Ys(0),xi(1+u),w(1),Wg(y),Y(Z)],[0,1])
f2=[sp.simplify(a-b_.subs(u,0)) for a,b_ in zip(F2,F2r)]; f1=[sp.simplify(a-b_.subs(u,0)) for a,b_ in zip(F1,F1r)]
print('{Y,Y*}: da',f2[0],' d(tau+a\')/V2:',sp.simplify(f2[1]/V2),'\n{Y*,Y}: da/V1:',sp.simplify(f1[0]/V1),' d(tau+a\')',f1[1])
print('--- relative sign of the xi^1 element and the gauge-parameter element (ratio to the two-point pairing)')
def el(a,c):
    n=inf(C(a(0),c(Z))); r=legs([a(0),xi(p),w(1),Wg(y),c(Z)],[0,1]); s=legs([a(0),xi(1+u),w(1),Wg(y),c(Z)],[0,1])
    return [sp.simplify((i-j.subs(u,0))/n) for i,j in zip(r,s)]
eE,eA,eY,eS=el(E,A),el(A,E),el(Y,Ys),el(Ys,Y)
# each as coefficient of (V1 or V2)
for nm,e,v1,v2 in (('{E,A}',eE,0,0),('{A,E}',eA,0,0),('{Y,Y*}',eY,0,0),('{Y*,Y}',eS,0,0)):
    print(nm,'da:',[sp.simplify(e[0]/q) for q in (V1,V2)],' d(tau+a\'):',[sp.simplify(e[1]/q) for q in (V1,V2)])
quarter=Q(1,4)
assert ok(eE[0],-quarter*V2) and ok(eA[1],-quarter*V1) and ok(eY[1],-quarter*V2) and ok(eS[0],-quarter*V1)
assert ok(eE[1]) and ok(eA[0]) and ok(eY[0]) and ok(eS[1])
print('xi^1 element: V1 d(tau+a\')+V2 da ;  gauge element: V2 d(tau+a\')+V1 da ;  sum (V1+V2)dS')
print('--- 2. unit: x_perp')
t=sp.Symbol('t',positive=True)
fp=lambda f: sp.series(f,t,0,3).removeO().coeff(t,0)
prim=-sp.coth(t/2)/2                            # primitive of 1/(4 sinh^2)
assert abs(float((sp.diff(prim,t)-1/(4*sp.sinh(t/2)**2)).subs(t,1.3)))<1e-12
FPperp=-Q(1,2)-fp(prim); assert FPperp==-Q(1,2)
# (1/4alpha')(sigma-bar eps sigma-bar)=4 eps, <tau tau>=alpha'/4 : 1/4 per order, two orders
S4=-2*Q(1,4)*FPperp/2; assert S4==Q(1,8); print('S4 =',S4,'x~^2 R = h R with h=x~^2/8 (SWY mass term)')
print('--- neutral level-0 trace from the D373 theta sum')
mp.mp.dps=30
def level0(tau_s,N=mp.mpf(10)**-9):             # N = q^(1/2) of the neutral strip
    q=N; x=1j*tau_s/(2*mp.pi)                    # theta_3=1+2 q^(1/2)cos(2 pi x)
    th3=lambda x: 1+2*q*mp.cos(2*mp.pi*x); th4=lambda x: 1-2*q*mp.cos(2*mp.pi*x)
    f=lambda th: th(0)**3*th(x)**2/th(0)
    NS=(f(th3)-f(th4))/(2*q)
    R=(2*mp.cos(mp.pi*x))**2*2**2/mp.mpf(2)      # theta_2 term over 2 q^(1/2)
    return NS,R
for s_ in (0.3,1.7,4.0):
    NS,R=level0(mp.mpf(s_)/2); cc=mp.cosh(mp.mpf(s_)/2)
    assert abs(NS-(6+4*cc-2))<1e-8 and abs(R-(4+4*cc))<1e-8
print('NS 6+4cosh(tau/2)-2 ; R 4+4cosh(tau/2) ; difference 0 pointwise')
print('--- 4. Ramond potentials')
Xl=-sp.coth(t/2)/2; Xt=-1/(2*sp.sinh(t/2)); Ip=1/(4*sp.sinh(t/2)**2)
for val in (0.4,1.9):
    assert abs(float((sp.diff(Xl,t)-Ip).subs(t,val)))<1e-12
    assert abs(float((sp.diff(Xt,t)-Ip*sp.cosh(t/2)).subs(t,val)))<1e-12
S_ex=lambda s_: 1.8+0.7*s_**2/(1+s_)              # any S with S'(0)=0
dS=lambda s_: mp.diff(S_ex,s_)
TF=mp.mpf(3)
It=mp.quad(lambda s_: dS(s_)/(2*mp.sinh(s_/2)),[0,1,TF]); Il=mp.quad(lambda s_: dS(s_)*mp.coth(s_/2)/2,[0,1,TF])
print('sample section: int S\'/(2sinh) = %.6f, int S\' coth/2 = %.6f (neither zero)'%(It,Il)); assert It>0.1 and Il>0.1
# signed sum of potentials over the sector vanishes for every S
assert sp.simplify(6*Xl+4*Xt-4*Xl-4*Xt-2*Xl)==0
print('--- 5. exceptional sector: ghosts + xi^1 + gauge volume, arbitrary section')
vv=lambda s_,P:(mp.exp(s_)/(mp.exp(s_)-1)+mp.exp(s_)/(P*(P-mp.exp(s_))), 1/(mp.exp(s_)-1)+P**2/(P-mp.exp(s_)))
def total(dSf,da,P,att):
    """coefficients of R/C.  da'=dS-dtau-da.  att: both legs raised up to tau_F; else chart 2 with X at P(tau)"""
    def integrand(s_):
        G_=mp.coth(s_/2); dS_=dSf(s_); a_=da(s_); r_=dS_-a_
        V1_,V2_=(0,0) if att else vv(s_,P(s_))
        H=-G_*dS_/4+(V1_+V2_)*dS_/4
        X_=G_*dS_/8-(V1_*r_+V2_*a_)/4
        v1r,v2r=mp.exp(s_)/(mp.exp(s_)-1),1/(mp.exp(s_)-1)      # X on the gauge leg: reference, charge exact
        Vol=-((V2_-v2r)*r_+(V1_-v1r)*a_)/4
        return H,X_,Vol
    parts=[mp.quad(lambda s_:integrand(s_)[i],[1e-9,.5,1,2,TF]) for i in range(3)]
    left=-mp.quad(lambda s_:(dSf(s_)-2*da(s_)),[0,TF])/8
    return parts,mp.fsum(parts),left
for name,dsf,da,P,att in (
  ('constant S, both raised',lambda s_:mp.mpf(0),lambda s_:-mp.mpf(1)/2,None,True),
  ('varying S, both raised',dS,lambda s_:(dS(s_)-1)/2,None,True),
  ('varying S, X on strip ',dS,lambda s_:(dS(s_)-1)/2,lambda s_:-mp.mpf(2)*mp.exp(s_/2),False),
  ('varying S, lopsided a ',dS,lambda s_:dS(s_)/3-mp.mpf(1)/2,lambda s_:-mp.exp(s_/2),False)):
    pr,tt,lf=total(dsf,da,P,att)
    print('%s ghosts %.5f xi %.5f volume %.5f total %.5f ; predicted %.5f'%((name,)+tuple(map(float,pr))+(float(tt),float(lf))))
    assert abs(tt-lf)<1e-7
print('   -tau_F/8 for equal legs = 2 x (retained residue -1/16) x (mixed join tau_F); independent of S')
print('ALL CHECKS PASSED')
