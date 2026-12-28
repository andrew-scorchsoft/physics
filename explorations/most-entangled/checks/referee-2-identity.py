"""Exact test, in ANY gauge, of   E = W(g,(Lie_xi-2 alpha)g) + 1/8 oint g_kk g_ll - (1/4R) int g_tt tr h.
E = -(second-order part of A-(2/R)V) with the edge at r=R,t=0, from the constraint R[h]=K_ij K^ij-K^2 and the exact curvature.
W uses the covariant symplectic current; W_adm (int dK dh) differs by a corner term unless h is TT and synchronous.  g = two TT waves + a gauge change by a random polynomial 4-vector.
Everything is polynomial with rational coefficients, so the integrals over the ball and its edge are exact.  R=1.  Under a minute."""
import sympy as sp, random, itertools
from fractions import Fraction as Fr
from math import factorial
random.seed(3); t,x,y,z,e=sp.symbols('t x y z e'); X=(t,x,y,z); S=(x,y,z); I3=range(3); I4=range(4); q=sp.Rational
def df2(k): return sp.factorial2(k-1) if k>0 else 1
def mom(a): # integral of x^a over unit sphere / 4 pi
    return 0 if any(i%2 for i in a) else q(df2(a[0])*df2(a[1])*df2(a[2]),sp.factorial2(sum(a)+1))
def sph(f): return sum(c*mom(m) for m,c in sp.Poly(sp.expand(f),*S).terms())           # /4pi
def ball(f): return sum(c*mom(m)*q(1,sum(m)+3) for m,c in sp.Poly(sp.expand(f),*S).terms())
beta=(1-x**2-y**2-z**2)/2; eta=sp.diag(-1,1,1,1)
def wave(k,m,n,deg,s,a):
    f=a*(sum(k[i]*S[i] for i in I3)-3*s*t)**deg; g=sp.zeros(4)
    for i in I3:
        for j in I3: g[i+1,j+1]=(m[i]*m[j]-n[i]*n[j])*f
    return g
def lie(xi,g,bg): # Lie derivative of the symmetric tensor bg along the covariant-index-free vector xi^a
    return sp.Matrix(4,4,lambda a,b:sp.expand(sum(xi[c]*sp.diff(bg[a,b],X[c])+bg[c,b]*sp.diff(xi[c],X[a])+bg[a,c]*sp.diff(xi[c],X[b]) for c in I4)))
def rnd(deg):
    ms=[m for m in itertools.product(range(deg+1),repeat=4) if sum(m)<=deg]
    return sum(q(random.randint(-3,3),random.randint(1,3))*t**m[0]*x**m[1]*y**m[2]*z**m[3] for m in random.sample(ms,5))
def data(g):
    h=g[1:,1:].subs(t,0); N=[g[0,i+1] for i in I3]
    K=sp.Matrix(3,3,lambda i,j:sp.expand((sp.diff(g[i+1,j+1],t)-sp.diff(N[i],S[j])-sp.diff(N[j],S[i]))/2)).subs(t,0)
    return h.applyfunc(sp.expand),K.applyfunc(sp.expand)
def dot(a,b): return sum(a[i,j]*b[i,j] for i in I3 for j in I3)
def E(h,K):
    # curvature to order e^2, all index sums explicit
    gi1=-h; gi2=h*h; dh=[[[sp.diff(h[i,j],S[k]) for k in I3] for j in I3] for i in I3]
    G0=[[[ (dh[i][j][k]+dh[i][k][j]-dh[j][k][i])/2 for k in I3] for j in I3] for i in I3]
    G1=G0; G2=[[[sp.expand(sum(gi1[i,m]*G0[m][j][k] for m in I3)) for k in I3] for j in I3] for i in I3]
    r1=lambda j,k:sum(sp.diff(G1[i][j][k],S[i])-sp.diff(G1[i][j][i],S[k]) for i in I3)
    r2=lambda j,k:sum(sp.diff(G2[i][j][k],S[i])-sp.diff(G2[i][j][i],S[k]) for i in I3)+sum(G1[i][i][m]*G1[m][j][k]-G1[i][k][m]*G1[m][j][i] for i in I3 for m in I3)
    R1=sp.expand(sum(r1(j,j) for j in I3)); R2=sp.expand(sum(r2(j,j) for j in I3)+sum(gi1[j,k]*r1(j,k) for j in I3 for k in I3))
    assert R1==0
    tr=h.trace(); hn=[sum(h[i,j]*S[j] for j in I3) for i in I3]; nn=sum(hn[i]*S[i] for i in I3)
    trs=tr-nn; sq=dot(h,h)-2*sum(a*a for a in hn)+nn**2          # trace and square of the part tangent to the edge
    A2=sph(trs**2/8-sq/4); V2=ball(tr**2/8-dot(h,h)/4)
    return ball(beta*(dot(K,K)-K.trace()**2))/2-ball(beta*R2)/2-A2+2*V2
def Wadm(g1,g2):
    h1,K1=data(g1); h2,K2=data(g2)
    return ball(dot(K1,h2)-K1.trace()*h2.trace()-dot(h1,K2)+h1.trace()*K2.trace())/4
s4=(-1,1,1,1)
def W(g1,g2):   # covariant current of Lee-Wald / Hollands-Wald: P^{abcdef}(g2_bc d_d g1_ef - g1_bc d_d g2_ef), a = t
    T=lambda g:sum(g[a,a]*s4[a] for a in I4)
    def P(u,v): # u_bc d_d v_ef contracted with P^{t bcdef}, index t raised (factor -1)
        dv=lambda e_,f,d_:sp.diff(v[e_,f],X[d_]); tv=T(v); tu=T(u)
        w=sum(u[b,c]*s4[b]*s4[c]*dv(0,b,c) for b in I4 for c in I4)
        w-=sum(u[b,c]*s4[b]*s4[c]*dv(b,c,0) for b in I4 for c in I4)/2
        w-=sum(u[0,c]*s4[c]*sp.diff(tv,X[c]) for c in I4)/2
        w-=tu*sum(dv(0,f,f)*s4[f] for f in I4)/2
        w+=tu*sp.diff(tv,t)/2
        return -w
    return sp.Rational(1,4)*ball(sp.expand(P(g2,g1)-P(g1,g2)).subs(t,0))
xi=[(1-x**2-y**2-z**2-t**2)/2,-t*x,-t*y,-t*z]
fr=((1,2,2),(2,1,-2),(2,-2,1))
base=wave(fr[0],fr[1],fr[2],3,1,q(1,30))+wave(fr[1],fr[2],fr[0],2,-1,q(1,7))
def test(name,zeta):
    g=(base+lie(zeta,None,eta)).applyfunc(sp.expand); h,K=data(g)
    gp=(lie(xi,None,g)+2*t*g).applyfunc(sp.expand); e0=E(h,K); w=W(g,gp); wa=Wadm(g,gp); g0=g.subs(t,0)
    nn=sum(g0[i+1,j+1]*S[i]*S[j] for i in I3 for j in I3); tn=sum(g0[0,i+1]*S[i] for i in I3)
    kl=sph((g0[0,0]+nn)**2-4*tn**2)/8; c=ball(g0[0,0]*h.trace())
    d=sp.nsimplify(e0-w-kl); print(name,'E',e0,' W',w,' W_adm-W',wa-w,' edge',kl,' E-W-edge',d,' int g_tt tr h',c,' ratio',d/c if c!=0 else '-',flush=True)
test('TT gauge',[0]*4)
r2=x**2+y**2+z**2
test('space gauge',[0]+[rnd(2) for _ in I3])
for k in range(3): test('any gauge',[rnd(2) for _ in I4])
