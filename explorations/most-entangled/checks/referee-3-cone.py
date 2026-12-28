"""Referee 3, structural proof on ONE light cone (D = 4, every l, both parities).  Run: python referee-3-cone.py   (seconds)
s(u) = frame metric perturbation on the cone of the lower tip, u affine; all quantities per <s^2>=1 on the sphere, sizes over 4 pi.
A. the Newman-Penrose/master-field relation, from an explicit odd metric with l symbolic
B. first-order edge condition: g = -u(rho/2 - delta)
C. the edge displacement drops out
D. the bilinear identity, for all pairs of powers, l symbolic
E. the same functional in (A)dS4, and the known Killing-horizon case
F. tensor waves in D > 4: the rule fails."""
import sympy as sp
u,R,lam,n,m,eps=sp.symbols('u R lam n m eps',positive=True); mu=lam-2
# A ------------------------------------------------------------------
t,r,th,ph=sp.symbols('t r theta phi'); Y=sp.Function('Y')(th); psi=sp.Function('psi')(t,r)
X=sp.sin(th)*sp.diff(Y,th)
h1=r*sp.diff(psi,t); h0=sp.diff(r*psi,r)
x=[t,r,th,ph]; g0=sp.diag(-1,1,r**2,r**2*sp.sin(th)**2); h=sp.zeros(4); h[0,3]=h[3,0]=h0*X; h[1,3]=h[3,1]=h1*X
gi=g0.inv()
G0=[[[sum(gi[a,d]*(sp.diff(g0[d,b],x[c])+sp.diff(g0[d,c],x[b])-sp.diff(g0[b,c],x[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def cov(T,rank):      # covariant derivative of a lower-index tensor given as dict function
    def D(*idx):
        *i,c=idx; v=sp.diff(T(*i),x[c])
        for k in range(rank):
            for d in range(4):
                if G0[d][i[k]][c]!=0:
                    j=list(i); j[k]=d; v-=G0[d][i[k]][c]*T(*j)
        return v
    from functools import lru_cache
    return lru_cache(None)(D)
H=lambda a,b:h[a,b]
D1=cov(H,2); D2=cov(D1,3)
Riem=lambda a,b,c,d: (D2(a,d,b,c)+D2(b,c,a,d)-D2(a,c,b,d)-D2(b,d,a,c))/2     # flat background
l=[1,1,0,0]
val=sum(l[a]*l[c]*Riem(a,2,c,3) for a in (0,1) for c in (0,1))
Lsub={sp.diff(Y,th,3):None}
Y2=-lam*Y-sp.cos(th)/sp.sin(th)*sp.diff(Y,th)
def red(e):
    e=e.subs(sp.diff(Y,th,3),sp.diff(Y2,th)).subs(sp.diff(Y,th,2),Y2).subs(sp.diff(Y,th,2),Y2)
    for k in (3,2):      # wave equation
        pass
    wt=sp.diff(psi,r,2)-lam*psi/r**2
    e=e.subs(sp.diff(psi,(t,3)),sp.diff(wt,t)).subs(sp.diff(psi,(t,2),r),sp.diff(wt,r)).subs(sp.diff(psi,(t,2)),wt)
    return sp.simplify(e)
L=lambda f: sp.diff(f,t)+sp.diff(f,r)
cand=L(L(r*psi))/r           # claimed: R_{l theta l phi} ~ L^2(r psi) x angular
ratio=sp.simplify(red(sp.expand(val))/red(sp.expand(cand)))
print('A. R_(l th l ph) / [L^2(r psi)/r] =',ratio,'  (no t, r derivatives of psi left => master field relation u s_uu-type holds)')
# B ------------------------------------------------------------------
rho=u**n                       # rho = DDs, any power
delta=sp.integrate(sp.Rational(1,2)*u**2*sp.diff(rho,u),(u,0,u))/u**2
g=sp.integrate(sp.expand(-rho/2-delta),(u,0,u))
print('B. g + u(rho/2-delta) =',sp.simplify(g+u*(rho/2-delta)))
# C ------------------------------------------------------------------
U1,U2,W,B,IB,q=sp.symbols('U1 U2 W B IB q')     # q=rho/2-delta at the edge, IB=int u^2 B
ath=-(U2-W+lam*U1**2/R+U1*q); A2=U1**2+2*R*U2-2*R**2*B; IA=R**2*U2+R*U1**2-2*IB
tot=R**2*ath-R*A2+3*IA
print('C. d_k(R^2 E) - (R^2 W+2R^3 B-6 IB) at the stationary edge =',sp.simplify((tot-(R**2*W+2*R**3*B-6*IB)).subs(U1,-R*q/mu)))
# D ------------------------------------------------------------------
I=lambda f: sp.integrate(sp.expand(sp.powsimp(sp.expand(f),force=True)),(u,0,R))
def rhs(a,b):     # polarised: s=u^a , u^b
    om=lambda k: sp.Rational(1,2)*k/(k+2)*u**(k-1)
    Wb=mu/2*I(u**2*om(a)*om(b))
    Bf=a*b*u**(a+b)/(8*(a+b+1)*(a+b))
    return R**2*Wb+2*R**3*Bf.subs(u,R)-6*I(u**2*Bf)
def lhs(a,b,l2=lam):
    f=lambda k: k/(k+2)*u**(k+1)
    return (R**2*I(sp.diff(f(a),u)*sp.diff(f(b),u)+l2*f(a)*f(b)/u**2)-I(u**2*sp.diff(f(a),u)*sp.diff(f(b),u)))/8
print('D. identity for all pairs of powers, l symbolic: difference =',sp.simplify(lhs(n,m)-rhs(n,m)))
# E ------------------------------------------------------------------
rs,T=sp.symbols('rs T',positive=True)      # dS of radius 1, r = tanh rs, cone from p=-T to the edge rs=T
xi=lambda x,p,q: 2*sp.sinh((x-p)/2)*sp.sinh((q-x)/2)/sp.sinh((q-p)/2)
P=sp.symbols('P'); V=2*rs-T; rr,RR=sp.tanh(rs),sp.tanh(T)
z=lambda e: e/2/sp.cosh(rs)**2           # component along d/du, u = areal radius
num=lambda e:[abs(sp.N(e.subs({rs:a,T:b}))) for a,b in ((.3,.9),(.5,.7),(1.1,1.9))]
print('E. dS: xi on the cone minus (u-u^2/R) :',max(num(z(xi(V,-T,T))-(rr-rr**2/RR))))
dp=sp.diff(xi(sp.Symbol('v'),P,T),P).subs({sp.Symbol('v'):V,P:-T})
print('   dS: d_k xi along the cone minus -(1-u/R)^2/2 :',max(num(z(dp)+(1-rr/RR)**2/2)),'(same functional as flat space)')
# F ------------------------------------------------------------------
N,k2=sp.symbols('N k2',positive=True)
J=lambda c,e: c*R**(e+1)/(e+1)            # int_0^R c u^e
b0=m/(8*N*(2*m+1)); p=2*m+N
lhsT=J(N*(N-1)*(N-2)/2*b0+k2/8,p-2)*R**2+N*b0*R**(p+1)-N**2*(N+1)/2*J(b0,p)
rhsT=(R**2*J(p**2/4+k2+N*(N-2)/4,p-2)-J(p**2/4,p))/8
dT=sp.factor(sp.simplify((lhsT-rhsT)/R**(p+1)))
print('F. tensor waves, D=N+2: mismatch in d_k[R^2(E+4GK)] =',dT); print('   N=3:',sp.factor(dT.subs(N,3)),'  N=8:',sp.factor(dT.subs(N,8)))
