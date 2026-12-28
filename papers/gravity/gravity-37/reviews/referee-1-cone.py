"""Exact equations along a null cone, Step 1 of Theorem 5, tested from a general metric.
g = -2 e^{2b} dw du + V dw^2 + gam_AB (dx^A-U^A dw)(dx^B-U^B dw), l = d_u affine on w=0 when b(w=0)=b(x) const in u.
All functions are random polynomials of (w,u,x,y); everything is evaluated in exact fractions at one point of w=0.
Checks  d(a w_A) and d(a th_k) with the Ricci tensor kept, so vacuum is not assumed."""
import sympy as sp, random
random.seed(5)
w,u,x,y=X=sp.symbols('w u x y')
pt={w:0,u:sp.Rational(3,2),x:sp.Rational(1,3),y:-sp.Rational(1,2)}
def rp(deg=3,n=7,base=0,W=True):
    e=sp.Rational(base)
    for _ in range(n):
        m=1
        for _ in range(random.randint(1,deg)): m*=random.choice(X if W else [u,x,y])
        e+=sp.Rational(random.randint(-3,3),7)*m
    return e
nn=1+w*rp()              # e^{2b}: equal to 1 on w=0, so u is affine there
V=rp(); U1=rp(); U2=rp()
g11=rp(base=3); g22=rp(base=4); g12=rp(base=0)
G=sp.Matrix([[g11,g12],[g12,g22]]); Uv=sp.Matrix([U1,U2]); lo=G*Uv
g=sp.zeros(4)
g[0,1]=g[1,0]=-nn
g[0,0]=V+(Uv.T*G*Uv)[0]
for A in range(2):
    g[0,2+A]=g[2+A,0]=-lo[A]
    for B in range(2): g[2+A,2+B]=G[A,B]
def ev(e): return sp.nsimplify(sp.expand(e).subs(pt)) if e!=0 else sp.Integer(0)
# jets at the point: metric to 2nd derivs
g0=g.subs(pt); gi=g0.inv()
d1=[[[ev(sp.diff(g[i,j],X[k])) for k in range(4)] for j in range(4)] for i in range(4)]
d2=[[[[ev(sp.diff(g[i,j],X[k],X[m])) for m in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
def Gl(i,j,k): return sp.Rational(1,2)*(d1[i][j][k]+d1[i][k][j]-d1[j][k][i])
Gam=[[[sum(gi[i,m]*Gl(m,j,k) for m in range(4)) for k in range(4)] for j in range(4)] for i in range(4)]
def Riem(a,b,c,d):
    r=sp.Rational(1,2)*(d2[a][d][b][c]+d2[b][c][a][d]-d2[a][c][b][d]-d2[b][d][a][c])
    return r+sum(g0[e,f]*(Gam[e][b][c]*Gam[f][a][d]-Gam[e][b][d]*Gam[f][a][c]) for e in range(4) for f in range(4))
Ric=sp.Matrix(4,4,lambda b,d:sum(gi[a,c]*Riem(a,b,c,d) for a in range(4) for c in range(4)))
Rs=sum(gi[a,b]*Ric[a,b] for a in range(4) for b in range(4))
# frame on w=0: l = d_u, l_a=-dw. k: null, normal to cuts, l.k=-1, k^w=1: k = d_w + U^A d_A + (V/2) d_u
# geometric quantities as functions on w=0
W0=lambda e: e.subs(w,0)
G_=W0(G); Gi=G_.inv(); det=G_.det(); a=sp.sqrt(det)
chi=sp.diff(G_,u)/2                                   # expansion tensor of l
thl=sp.diff(sp.log(det),u)/2
sig=chi-G_*thl/2
# omega_A = k.nabla_A l = g(k, nabla_A d_u) ; nabla_A d_u = Gam^i_{A u} d_i ; k_i = g(k,.)
k=[1,W0(V)/2,W0(U1),W0(U2)]
def Gl0(i,j,kk): return sp.Rational(1,2)*W0(sp.diff(g[i,j],X[kk])+sp.diff(g[i,kk],X[j])-sp.diff(g[j,kk],X[i]))
om=[sum(k[i]*Gl0(i,2+A,1) for i in range(4)) for A in range(2)]
xs=[x,y]
# theta_k = 1/2 gam^{AB} L_k gam  (k extended as d_w+U^A d_A+V/2 d_u off w=0: only tangential projection matters)
LkG=sp.zeros(2)
for A in range(2):
  for B in range(2):
    LkG[A,B]=W0(sp.diff(G[A,B],w))+W0(V)/2*sp.diff(G_[A,B],u)+sum(W0(Uv[C])*sp.diff(G_[A,B],xs[C])+G_[C,B]*sp.diff(W0(Uv[C]),xs[A])+G_[A,C]*sp.diff(W0(Uv[C]),xs[B]) for C in range(2))
thk=sum(Gi[A,B]*LkG[A,B] for A in range(2) for B in range(2))/2
p3={k_:v for k_,v in pt.items() if k_!=w}
E=lambda e: sp.simplify(sp.sympify(e).subs(p3))
def chr2():
    return [[[sum(Gi[i,m]*(sp.diff(G_[m,j],xs[kk])+sp.diff(G_[m,kk],xs[j])-sp.diff(G_[j,kk],xs[m])) for m in range(2))/2 for kk in range(2)] for j in range(2)] for i in range(2)]
c2=chr2()
sm=Gi*sig                                             # sigma^A_B
divs=[sum(sp.diff(sm[B,A],xs[B])+sum(c2[B][B][C]*sm[C,A]-c2[C][B][A]*sm[B,C] for C in range(2)) for B in range(2)) for A in range(2)]
kv=[E(q) for q in k]
for A in range(2):
    lhs=E(sp.diff(a*om[A],u)); rhs=E(a*divs[A]-a*sp.diff(thl,xs[A])/2)
    ric=Ric[1,2+A]
    print('omega_%d: (lhs-rhs)/(a R_lA) ='%(A+1), sp.simplify((lhs-rhs)/(E(a)*ric)))
omU=[sum(Gi[A,B]*om[B] for B in range(2)) for A in range(2)]
div=sum(sp.diff(a*omU[A],xs[A]) for A in range(2))/a
om2=sum(om[A]*omU[A] for A in range(2))
def curv2():
    R=0
    def Rm(i,j,kk,m): return sp.diff(c2[i][j][m],xs[kk])-sp.diff(c2[i][j][kk],xs[m])+sum(c2[i][kk][n]*c2[n][j][m]-c2[i][m][n]*c2[n][j][kk] for n in range(2))
    return sum(Gi[j,m]*sum(Rm(i,j,i,m) for i in range(2)) for j in range(2) for m in range(2))
R2=E(curv2())
lhs=E(sp.diff(a*thk,u)); rest=E(-a*div+a*om2)-E(a)*R2/2
Glk=sum(Ric[1,j]*kv[j] for j in range(4))+Rs/2
print('theta_k: (lhs-rhs)/(a G_lk) =', sp.simplify((lhs-rest)/(E(a)*Glk)), ' (G_lk = Lambda when R_ab = Lambda g_ab)')
s2=E(sum(sm[A,B]*sm[B,A] for A in range(2) for B in range(2)))
print('Raychaudhuri for sqrt a:', sp.simplify((E(sp.diff(sp.sqrt(a),u,2))+E(sp.sqrt(a))*(s2+Ric[1,1])/2)))
