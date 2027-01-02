#!/usr/bin/env python3
"""q->0 orders, level-zero part of K_v, b0 K_v (D531 eq 3), residue sign, R and rho dependence."""
import sympy as S, numpy as np
from collar_geom import *
from check_full_source import QKv,QK,residue,S_up,gl,col
def ok(c_,m):
    assert c_,m
    print('PASS',m)
G0=Geo()
# ---- 1. orders at q->0 (two generic tests per quantity; slopes from q=1e-3,2e-3)
def slope(f): return np.log2(abs(f(2e-3)/f(1e-3)))
def P(q,e,m,G=G0): return G.pts(e,m,q)
for e in (1,-1):
  for m in (1,-1):
    def XPgen(q):
        v,dv,y,dy,u,x=P(q,e,m); return plain(mul(eta(L[1]),eta(L[2]),[(1.,[('R',L[0])])]),mul(Xi(u,y),Phi(v,y,x)),1.5)
    def Xb(q):
        v,dv,y,dy,u,x=P(q,e,m); T=mul(eta(L[1]),eta(L[2]),c(L[4]),[(1.,[('R',L[0])])]); return plain(T,mul(Xi(u,y),bPhi(v,dv,y,dy,x)),1.5)
    s1,s2=slope(XPgen),slope(Xb)
    assert abs(s1-2)<.01 and abs(s2-1)<.01
    # seam form stays finite and tends to the attached one
    T,qR=tests('A')[3][1:]
    q=1e-5; v,dv,y,dy,u,x=P(q,e,m)
    se=with_op(T,pco(u),bPhi(v,dv,y,dy,x),qR); at=.25*dv*plain(T,mul(J(u),W(x)),qR)
    assert abs(se-at)<1e-3*abs(at)
ok(True,'Xi Phi=O(q^2), Xi b_qPhi=O(q), X(u)b_qPhi -> (1/4) z\' J(u) cO(x): no 1/q term, no q=0 endpoint (both collars, both images)')
# ---- 2. level zero of K_v, exact
a,r,q=S.symbols('alpha rho q',positive=True); t=1/(2*a)
def g(w): return t+w/(a**2*(1-t*w))
def lev0(z,y,u,x):       # coefficient of N0 in Xi b_q Phi; second argument pair exact in q
    zp,yp=S.diff(z,q),S.diff(y,q)
    return (zp*(x-y)-yp*(x-z))*(-(u-y)**2/2)/((z-x)*(z-y)*(x-y)**2)
z_,y_=g(S.I*r*q),g(-S.I*r*q)
f=S.simplify(lev0(z_,y_,t,-t)-lev0(y_,z_,t,-t)); print('   + collar, image-summed level-0 density:',S.factor(f))
one=S.simplify(lev0(z_,y_,t,-t)); print('   one image:',S.factor(one))
ok(f==0 and one.subs({a:3,r:S.Rational(1,6),q:1})!=0,'level 0: each image alone contains N0=c dc dxi d2xi e^{-7phi/2}DeltaTheta, but the two images cancel exactly for all q, alpha, rho: P0 K_v=0')
def far(Lam,fn):
    T=mul(c(L[1]*Lam),c(L[2]*Lam),[(1.,[('R',L[0]*Lam)])]); return fn(T,-.5,G0)/residue(T,-.5)
a1,a2=far(30.,QKv),far(60.,QKv); b1,b2=far(30.,QK),far(60.,QK)
print('   Q_BK_v/residue at Lambda=30,60:',a1,a2,'  Q_BK/residue:',b1,b2)
ok(abs(a2/a1-.25)<.02 and abs(b2/b1-.25)<.02,'both Q_B K and Q_B K_v fall as Lambda^-2 against the residue: their lowest level is 2')
# graded content of K_v: level n coefficients of the one-form are homogeneous of degree n in all positions
def ghost(n,G=(3,S.Rational(1,6))):
    """components of K_v with level n carried entirely by c and xi modes (no phi/matter descendants)"""
    sub={a:G[0],r:G[1]}; out={}
    for e in (1,-1):
        for m in (1,-1):
            zz,yy=(z_,y_) if m==1 else (y_,z_)
            if e==-1: zz,yy=[-k.subs(q,-q) for k in (zz,yy)]      # g_-(w)=-g_+(-w)
            zz,yy=[S.together(k.subs(sub)) for k in (zz,yy)]; x=-e*t.subs(sub); u=-x
            zp,yp=S.diff(zz,q),S.diff(yy,q); pre=1/((zz-x)*(zz-yy)*(x-yy)**2)
            for A in range(0,n+2):
                for B in range(A+1,n+2):
                    for C in range(1,n+3):
                        for D in range(C+1,n+3):
                            if (A+B-1)+(C+D-3)!=n: continue
                            cc=lambda p,w_:p**A*w_**B-p**B*w_**A
                            xx=(u**C-yy**C)*D*yy**(D-1)-(u**D-yy**D)*C*yy**(C-1)
                            out[A,B,C,D]=out.get((A,B,C,D),0)+e*m*pre*xx*(zp*cc(yy,x)-yp*cc(zz,x))
    qn_,qw_=gl(0,1,40)
    return {k:np.sum(qw_*S.lambdify(q,S.together(v),'numpy')(qn_.astype(complex))) for k,v in out.items()}
for n in (0,1,2,3,4):
    d=ghost(n); mx=max(abs(v) for v in d.values()); print(f'   level {n}: max |coefficient| {mx:.3e}', {k:complex(f"{v:.5g}") for k,v in d.items()} if n==2 else '')
    assert (mx<1e-15) if n in (0,1,3) else mx>1e-9
ok(True,'K_v: only even levels 2,4,...; (A,B,C,D) = d^Ac d^Bc d^Cxi d^Dxi/(A!B!C!D!) times e^{-7phi/2}DeltaTheta')
# minimal L0 by sector: picture -1/2 ghost 0 has no L0=0 state => X0 N0=0
def minL0(pic,gh):
    best=[]
    for k in range(-8,9):             # net xi number k; c number gh+k
        n=gh+k; qf=S.Rational(pic)-k
        L0=S.Rational(n*(n-3),2)+S.Rational(abs(k)*(abs(k)+1),2)-qf*(qf+2)/2+S.Rational(5,8); best.append((L0,k))
    return min(best)
ok(minL0(S.Rational(-1,2),0)[0]==1 and minL0(S.Rational(-1,2),-1)[0]==2 and minL0(S.Rational(-3,2),0)[0]==0,'min L0: 1 at (P-1/2,gh0), 2 at (P-1/2,gh-1), 0 at (P-3/2,gh0): X0 P0K_v=0, X0 b0 P0K_v=0')
# ---- 3. b0 K_v, D531 (3)
def b0(T,inner,qR,N=256):
    s=(.8*np.exp(2j*np.pi*(np.arange(N)+.5)/N)).reshape(1,N)
    return np.squeeze(np.mean(s*s*plain(mul(T,b(s)),inner,qR),axis=-1))
w=0
for e in (1,-1):
  for m in (1,-1):
    for qq in (.2,.9):
      v,dv,y,dy,u,x=P(qq,e,m)
      for T in (mul(eta(L[1]),eta(L[2]),c(L[4]),c(L[3]),[(1.,[('R',L[0])])]),mul(eta(L[1]),eta(L[2]),eta(L[5]),xi(L[6],1),c(L[4]),c(L[3]),c(L[7]),b(-1.7+1.5j),[(1.,[('R',L[0])])])):
        lhs=b0(T,mul(Xi(u,y),bPhi(v,dv,y,dy,x)),1.5); JYO=mul(J(v),Yd(y),O(x))
        rhs=plain(T,add(*[scal(k_,mul(Xi(u,y),c(s_),JYO)) for k_,s_ in((y*dv-v*dy,x),(-x*dv,y),(x*dy,v))]),1.5)
        assert abs(rhs)>1e-9; w=max(w,abs(lhs-rhs)/abs(rhs)); assert abs(lhs)/abs(rhs)<2
ok(w<1e-11,f'D531 eq (3) for b0 K_v holds as written, defect {w:.1e}; b0 K_v != 0')
# ---- 4. dependence on R (K only) and rho (K_v only)
T,qR=tests('A')[1][1:]
dK=(QK(T,qR,Geo(R=.401))-QK(T,qR,Geo(R=.399)))/.002
x,wx=gl(-G0.t,G0.t,40); xx=col(x)+0j
pr=-(.25j)*sum(np.sum(wx*QB(T,mul(J(s*1j*.4+xx),O(xx)),qR)) for s in (1,-1))
ok(abs(dK-pr)<1e-4*abs(pr),'dK/dR = -(i/4) sum_{+-} int_{-t}^{t} dv J(+-iR+v)O(v), a nonzero state')
ok(abs(QKv(T,qR,Geo(R=.4))-QKv(T,qR,Geo(R=.5)))==0 and abs(QKv(T,qR,Geo(rho=.3))-QKv(T,qR,G0))>1e-6,'K_v does not involve R; it depends on rho_U (and alpha)')
s5,s4=S_up(T,qR,Geo(R=.5)),S_up(T,qR,G0)
ok(abs((s5-s4)+(QK(T,qR,Geo(R=.5))-QK(T,qR,G0)))<1e-8*abs(s5-s4),'S_up(R)-S_up(R\') = -Q_B[K(R)-K(R\')] with K_v unchanged')
print('ALL PASS')
