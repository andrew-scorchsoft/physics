"""Blind derivation from SWY (2.27): integrate mu,mubar,lambda exactly at fixed commuting w,chi,D.
 S = wb(h + iD.tau)w - 2i chi mub Sig mu + i(mub w lam + mu wb lam)
Regular insertions of relative weight 2 (chi=1,w=-1,mu=-1/2,lam=3/2,D=2):
 b: h^2 wb w ; d: h wb iD.tau w ; p: D^2 wb w ; c: h * R mass
 e,f: h * each mixing orientation ; s,t: mixing with iD.tau on the w end
 a: (wb tau^c w) lam tau^c (Sig chi) lam   (spin triplet x 6; the singlet x 6 vanishes identically)
 g: mub^A mu^B lam_A.lam_B   (spin singlet x 10)
 q: density."""
import random
import numpy as np
I=1j
sig=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
eps=np.array([[0,1],[-1,0]],complex)
# generators: mub 0-3, mu 4-7, lam(alpha,A) 8+4*alpha+A
mb=lambda A:A
mu=lambda A:4+A
lm=lambda a,A:8+4*a+A
def mul(x,y):
    r={}
    for m,c in x.items():
        for n,d in y.items():
            if m&n: continue
            s=0; t=m>>1
            while t: s+=bin(t&n).count('1'); t>>=1
            r[m|n]=r.get(m|n,0)+c*d*(-1 if s&1 else 1)
    return r
def mono(idx,c):
    r={0:c}
    for i in idx: r=mul(r,{1<<i:1})
    return r
def add(*xs):
    r={}
    for x in xs:
        for m,c in x.items(): r[m]=r.get(m,0)+c
    return r
Sig6=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]],complex)
TOP=(1<<16)-1
def rows(w,wb,D,chi):
    Dt=1j*sum(D[i]*sig[i] for i in range(3))
    Dw=Dt@w; Dwb=wb@Dt
    mass=[mono((mb(A),mu(B)),2j*chi*Sig6[A,B]) for A in range(4) for B in range(4) if Sig6[A,B]]
    # index raising on wb with eps so that wb^a lam_a and w^a lam_a give the singlet wb w
    E=lambda v,left:[mono((left(A),lm(a,A)),-1j*v[a]) for A in range(4) for a in range(2)]
    wl=eps@w          # w^a = eps^{ab} w_b
    e=E(wl,mb); f=E(wb,mu)
    es=E(eps@Dw,mb); fs=E(Dwb,mu)
    base=[*mass,*e,*f]
    ex={0:1}
    for t in base: ex=mul(ex,add({0:1},t))
    top=lambda ins: mul(add(*ins),ex).get(TOP,0)
    Wc=[wb@s@w for s in sig]
    # lam tau^c Sig lam with lam index raised so tensor transforms as triplet
    a=[]
    for c in range(3):
        T=eps@sig[c]    # symmetric, lam~w
        for al in range(2):
            for be in range(2):
                for A in range(4):
                    for B in range(4):
                        co=Wc[c]*T[al,be]*Sig6[A,B]*chi
                        if co: a.append(mono((lm(al,A),lm(be,B)),co))
    g=[mono((mb(A),mu(B),lm(al,A),lm(be,B)),eps[al,be]) for A in range(4) for B in range(4) for al in range(2) for be in range(2) if al!=be]
    sing=[mono((lm(al,A),lm(be,B)),eps[al,be]*Sig6[A,B]) for A in range(4) for B in range(4) for al in range(2) for be in range(2)]
    return dict(base=ex.get(TOP,0),c=top(mass),e=top(e),f=top(f),s=top(es),t=top(fs),a=top(a),g=top(g),
                singletx6=max([abs(v) for v in add(*sing).values()] or [0]))
random.seed(4)
for _ in range(4):
    w=np.array([random.randint(-3,3)+1j*random.randint(-3,3) for _ in range(2)]); 
    if not w.any(): w[0]=1
    wb=w.conj(); D=[random.randint(-3,3) for _ in range(3)]; chi=random.randint(1,3)
    r=(wb@w).real; DW=(1j*sum(D[i]*(wb@sig[i]@w) for i in range(3)))
    R=rows(w,wb,D,chi); B=R['base']
    f=lambda z: complex(round(z.real,6),round(z.imag,6))
    print("base/r^4",f(B/r**4),"c",f(R['c']/B),"e",f(R['e']/B),"f",f(R['f']/B),"s*r/(iD.W)",f(R['s']/B*r/DW),"t*r/(iD.W)",f(R['t']/B*r/DW),"a/h",f(R['a']/B/chi**2),"g*r",f(R['g']/B*r),"singlet",R['singletx6'])
    assert np.allclose([B/r**4,R['c'],R['e']/B,R['f']/B,R['a']/B/chi**2,R['g']/B*r],[1,0,4,4,16j,20])
    assert abs(R['s']*r-4*DW*B)<1e-6*abs(B)*r*r and R['singletx6']==0

# ---- radial algebra, separated samples and the four-source functional ----
import sympy as sp
h,D,m,r,e,x=sp.symbols('h D m r e x',positive=True)
G=1/(h**2+D**2); I=lambda n:(-1)**n*sp.diff(G,h,n)
A,b,d,g,p,s=sp.symbols('A b d g p s')  # A=q+4(e+f)+alpha a ; g=20*g ; s=4(s+t)
Dd=lambda F:D*sp.diff(F,D)
# density r^4[h A + g/r - b h^2 r - d h iDW - p D^2 r - s iDW/r]; iDW -> -D d/dD of exp(-iDW)
Z=A*h*I(4)+g*I(3)-b*h**2*I(5)+d*h*Dd(I(4))-p*D**2*I(5)+s*Dd(I(3))
# three-shape basis
a1,a2,a3=sp.symbols('a1:4')
eq=sp.together(Z-(a1*h*I(4)+a2*h**2*I(5)+a3*I(3)))
sol=sp.solve(sp.Poly(sp.numer(eq),h,D).coeffs(),[a1,a2,a3],dict=True)[0]
rows={k:sp.expand(v) for k,v in sol.items()}; print("rows",rows)
print("rank incl p,s:",sp.Matrix([[sp.diff(v,z) for z in (A,b,d,g,p,s)] for v in rows.values()]).rank())
# D^{2m} relative samples
def S(M):
    ser=lambda F:sp.series(F.subs(h,1),D,0,2*M+1).removeO().coeff(D,2*M)
    return sp.expand(sp.simplify(ser(Z)/ser(I(4))))
Ss=[S(M) for M in range(4)]
for M,v in enumerate(Ss): print("S",M,v)
# Physical four-source observable, computed directly: weight h^2 dh, w-space r^4*r^4*r dr, exp(-h r - e^2 r^2/2).
# D is auxiliary: photon sources are shifts D->D+J; iDW after D-integration done by generating function in J (vector D)
# <F(D)> with four W^c: use F's w-density: iDW acts as: exp(-(1+dh)iDW) gives sources (1+dh)^4 and e^2r^2(1+2dh)/2.
hav=lambda expr: sp.integrate(sp.expand(expr)*h**2*sp.exp(-h*r),(h,0,sp.oo))/ (2/r**3)
W=r**6*sp.exp(-e**2*r**2/2)
def rad(f): return sp.simplify(sp.integrate(sp.expand(f)*W,(r,0,sp.oo))/sp.integrate(W/r,(r,0,sp.oo)))
obs=rad(hav(A*h+g/r-b*h**2*r))
# d: delta = 4 d h - d h e^2 r^2 
obs+=rad(hav(4*d*h-d*h*e**2*r**2))
# s: the iDW/r insertion => 4 s/r - s e^2 r   (sources + saddle), with sign fixed by  d -> d h
obs+=rad(4*s/r-s*e**2*r)
print("obs/<1/r> without p:",sp.expand(obs))
al=sp.symbols('al0:3')
print("interpolation to m=-1 :", sp.solve([sum(al)-1,sum((2*k+6)*al[k] for k in range(3))-4,sum(al[k]/sp.Integer(2*k+5) for k in range(3))-sp.Rational(1,3)],al))
print("combo 3*(5S0-7S1+3S2):",sp.expand(3*(5*Ss[0]-7*Ss[1]+3*Ss[2])))
combo=sp.expand(3*(5*Ss[0]-7*Ss[1]+3*Ss[2]))
assert sp.expand(combo-2*p-obs)==0

# ---- products with all 16 odd modes; direct integrals at the physical point ----
import mpmath as mp
w=np.array([1+2j,-1+1j]); wb=w.conj(); r=(wb@w).real; chi=2; h=chi**2
def tops():
    base=[mono((mb(A),mu(B)),2j*chi*Sig6[A,B]) for A in range(4) for B in range(4) if Sig6[A,B]]
    E=lambda v,left:[mono((left(A),lm(a,A)),-1j*v[a]) for A in range(4) for a in range(2)]
    base+=E(eps@w,mb)+E(wb,mu)
    ex={0:1}
    for t in base: ex=mul(ex,add({0:1},t))
    g=add(*[mono((mb(A),mu(B),lm(al,A),lm(1-al,B)),eps[al,1-al]) for A in range(4) for B in range(4) for al in range(2)])
    e=add(*E(eps@w,mb))
    T=lambda x:mul(x,ex).get(TOP,0)
    return ex[TOP],T(g),T(mul(g,g))/2,T(e),T(mul(e,e))/2,T(mul(g,e))
b,g1,g2,e1,e2,ge=tops(); b=b.real
print("first order g*r, e:",g1/b*r,e1/b,"| second order g^2 r^2/2:",g2/b*r*r,"(square of reduced/2 =",(g1/b*r)**2/2,") e^2/2:",e2/b,"(",(e1/b)**2/2,") ge r:",ge/b*r)
# physical four-source value of p: -p D^2 r, vs 2p<1/r>. Order: vector D Gaussian with J^4 source projection.
mp.mp.dps=20
# after h-integration F is c|D|^s ; use h^2dh numerically on closed forms I4, D^2 I5
G=lambda h,D:1/(h*h+D*D)
import sympy as sp
H,D=sp.symbols('H D',positive=True); I=lambda n:sp.lambdify((H,D),sp.simplify((-1)**n*sp.diff(1/(H**2+D**2),H,n)),'mpmath')
I3,I4,I5=I(3),I(4),I(5)
P4=lambda x:mp.exp(-x*x/2)*(x**4/120-x*x/12+mp.mpf(1)/8)*x*x   # angular-averaged J^4 coefficient, eps=1
hint=lambda f:mp.quad(lambda t:t*t*f(t,1),[0,.5,1,2,5,20,mp.inf])  # D=1, scaling below
rad=lambda s:mp.quad(lambda x:P4(x)*x**s,[0,1,2,4,8,14])
obs=lambda f:hint(f)*rad(-2)
norm=obs(lambda t,d:I3(t,d))    # unit <1/r>
print("direct physical response / <1/r>:  A h ->",mp.nstr(obs(lambda t,d:t*I4(t,d))/norm,10)," -b h^2 r ->",mp.nstr(-obs(lambda t,d:t*t*I5(t,d))/norm,10)," -p D^2 r ->",mp.nstr(-obs(lambda t,d:I5(t,d))/norm,10))
assert np.allclose([g1/b*r,e1/b,g2/b*r*r,e2/b,ge/b*r],[20,4,120,6,60])
assert abs(-obs(lambda t,d:I5(t,d))/norm-2)<1e-9
