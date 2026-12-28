"""Theorem 1c in a general gauge, from scratch, exact fractions, R=1.
gamma = l=2 TT wave (both parities) + Lie derivative of eta along a random polynomial vector.
E = 1/2 int beta (K_ij K_ij - K^2 - R_2[h]) - A_2[h] + 2 V_2[h]  (second-order metric removed with the constraint)
against W(gamma,(L_xi-2 alpha)gamma) + 1/8 oint g_kk g_ll - 1/4 int g_tt tr h, W from the Lee-Wald current.  Seconds."""
import sympy as sp, random, itertools as it
from math import prod
X=sp.symbols('t x y z'); t,x,y,z=X; F=sp.Rational; eta=[-1,1,1,1]; r2=x*x+y*y+z*z; N=range(4); I3=(1,2,3)
P=lambda e:sp.Poly(e,*X,domain='QQ')
d=lambda f,a:f.diff(X[a])
def df(n): return prod(range(n,0,-2)) if n>0 else 1
def mom(a,b,c): return 0 if (a%2 or b%2 or c%2) else F(df(a-1)*df(b-1)*df(c-1),df(a+b+c+1))   # sphere average, unit of 4 pi
def ball(f): return sum(c*mom(*m[1:])/(sum(m[1:])+3) for m,c in f.terms() if m[0]==0)
def sph(f): return sum(c*mom(*m[1:]) for m,c in f.terms() if m[0]==0)
def curl(h):
    e=lambda i,j,k:sp.LeviCivita(i,j,k)
    return [[P(sum((e(i,k,l)*d(h[l-1][j-1],k) for k in I3 for l in I3 if e(i,k,l)),P(0))) for j in I3] for i in I3]
# seed: l=2 odd tensor r^2 eps_(i|kl x_k M_l|j) + a x_(i X_j), with a chosen so that it is divergence-free; its curl is the even one
M=[[1,2,0],[2,-3,1],[0,1,2]]; M=sp.Matrix(M); v=[x,y,z]
def eps(i,k,l): return sp.LeviCivita(i,k,l)
u=[sum(eps(i,k,l)*v[k]*(M*sp.Matrix(v))[l] for k in range(3) for l in range(3)) for i in range(3)]      # odd l=2 vector X_i
h0=[[sp.expand(sum(eps(i,k,l)*v[k]*M[l,j]+eps(j,k,l)*v[k]*M[l,i] for k in range(3) for l in range(3))) for j in range(3)] for i in range(3)]
def TT(kind):
    a=sp.Symbol('a'); W=[[r2*h0[i][j]+a*(v[i]*u[j]+v[j]*u[i]) for j in range(3)] for i in range(3)]
    dv=[sp.expand(sum(sp.diff(W[i][j],v[j]) for j in range(3))) for i in range(3)]; s=sp.solve([q for e in dv for q in sp.Poly(e,x,y,z).coeffs()],a,dict=True)[0]
    H=[[P(W[i][j].subs(s)) for j in range(3)] for i in range(3)]
    return H if kind=='odd' else curl(H)
def evolve(h,k):   # solves the wave equation: h + t k + t^2/2 lap h + ...
    out=[[P(0)]*3 for _ in range(3)]
    for s,off in ((h,0),(k,1)):
        cur=s; n=off; fac=F(1)
        for _ in range(4):
            out=[[out[i][j]+cur[i][j]*P(fac*t**n) for j in range(3)] for i in range(3)]
            cur=[[sum((d(d(cur[i][j],a),a) for a in I3),P(0)) for j in range(3)] for i in range(3)]; fac=fac/((n+1)*(n+2)); n+=2
    return out
def R2(h):   # second-order part of the 3-d scalar curvature of delta+h, general h
    G=lambda i,j,k:(d(h[i][j],k+1)+d(h[i][k],j+1)-d(h[j][k],i+1))*P(F(1,2))    # lower-index first kind
    J=range(3); S=lambda g:sum(g,P(0))
    # R = g^{jk} g^{il}(d_i G_{l,jk} - d_j G_{l,ik} ...) -> use R_ijkl=1/2(..)+g^{mn}(G_m,jk.. ) ; R=g^ik g^jl R_ijkl
    Rl=lambda i,j,k,l:(d(d(h[i][l],j+1),k+1)+d(d(h[j][k],i+1),l+1)-d(d(h[i][k],j+1),l+1)-d(d(h[j][l],i+1),k+1))*P(F(1,2))
    quad=S(G(m,j,k)*G(m,i,l)-G(m,j,l)*G(m,i,k) for m in J for i in J for j in J for k in [i] for l in [j])
    lin=S(h[i][k]*Rl(i,j,k,j) for i in J for j in J for k in J)
    return quad-lin-lin
def test(seed,kind,gauge):
    random.seed(seed); g=[[P(0)]*4 for _ in N]
    A=TT('odd');B=TT('even'); c=[F(random.randint(-3,3)) for _ in range(4)]
    mix=lambda p,q:[[A[i][j]*P(p)+B[i][j]*P(q) for j in range(3)] for i in range(3)]
    H=evolve(mix(c[0],c[1]),mix(c[2],c[3]))
    for i in I3:
        for j in I3: g[i][j]=H[i-1][j-1]
    if gauge:
        ms=[m for m in it.product(range(4),repeat=4) if sum(m)<=3]
        ze=[P(sum(random.randint(-2,2)*prod(X[i]**m[i] for i in N) for m in random.sample(ms,7))) for _ in N]   # lower index
        if gauge=='spatial': ze[0]=P(0)
        g=[[g[a][b]+d(ze[b],a)+d(ze[a],b) for b in N] for a in N]
    h=[[g[i][j] for j in I3] for i in I3]; J=range(3); S=lambda q:sum(q,P(0))
    K=[[(d(g[i][j],0)-d(g[0][j],i)-d(g[0][i],j))*P(F(1,2)) for j in I3] for i in I3]
    trK=S(K[i][i] for i in J); tr=S(h[i][i] for i in J); hh=S(h[i][j]*h[i][j] for i in J for j in J); be=P((1-r2)/2)
    # linear constraint check
    lin=S(d(d(h[i][j],i+1),j+1) for i in J for j in J)-S(d(d(tr,i+1),i+1) for i in J); assert sp.expand(lin.as_expr().subs(t,0))==0
    n=[P(q) for q in v]; hn=[S(h[i][j]*n[j] for j in J) for i in J]; nn=S(hn[i]*n[i] for i in J); hnn2=S(hn[i]*hn[i] for i in J)
    # on the unit sphere: tr2 = tr-nn, |h_AB|^2 = hh-2|hn|^2+nn^2
    A2=sph((tr-nn)**2)/8-(sph(hh)-2*sph(hnn2)+sph(nn**2))/4; V2=ball(tr*tr)/8-ball(hh)/4
    E=F(1,2)*ball(be*(S(K[i][j]*K[i][j] for i in J for j in J)-trK*trK-R2(h)))-A2+2*V2
    xi=[P((1-t*t-r2)/2)]+[P(-t*q) for q in v]
    g2=[[S(xi[m]*d(g[a][b],m)+g[m][b]*d(xi[m],a)+g[a][m]*d(xi[m],b) for m in N)+P(2*t)*g[a][b] for b in N] for a in N]
    up=lambda a,b:eta[a] if a==b else 0
    def PP(a,b,c,dd,e,f): return up(a,e)*up(f,b)*up(c,dd)-F(1,2)*(up(a,dd)*up(b,e)*up(f,c)+up(a,b)*up(c,dd)*up(e,f)+up(b,c)*up(a,e)*up(f,dd)-up(b,c)*up(a,dd)*up(e,f))
    T=P(0)
    for q in it.product(N,repeat=5):
        w=PP(0,*q)
        if w: b,c_,dd,e,f=q; T+=P(w)*(g2[b][c_]*d(g[e][f],dd)-g[b][c_]*d(g2[e][f],dd))
    W=ball(T)
    kk=lambda s:g[0][0]+S(g[0][i+1]*n[i] for i in J)*P(2*s)+nn
    return E,W,sph(kk(1)*kk(-1))/8,-ball(g[0][0]*tr)/4
cal=None
for seed,ga in ((1,None),(2,None),(3,'spatial'),(4,'full'),(5,'full'),(6,'full')):
    E,W,c1,c2=test(seed,None,ga)
    if cal is None: cal=(E-c1-c2)/W; print('normalisation of the Lee-Wald current fixed on the first case:',cal)
    print(ga,' E =',E,'  E-(W+edge+lapse terms) =',E-cal*W-c1-c2,'  (without the two extra terms:',E-cal*W,')',flush=True)
