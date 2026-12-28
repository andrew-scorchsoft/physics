# independent check of pde_orig.eqs: symbolic Einstein-Maxwell-scalar-DeTurck residual for random polynomial fields at one point
import sympy as sp, numpy as np, random
from pde_orig import eqs
random.seed(3)
t,s,z,ph=X=sp.symbols('t s z phi'); s0,z0=sp.Rational(0),sp.Rational(37,100)
R=lambda:sp.Rational(random.randint(-20,20),60)
def rf(c): return c+R()+sum(R()*(s-s0)**i*(z-z0)**j for i in range(3) for j in range(3) if 0<i+j<=2)
Q=[rf(1),rf(1),rf(1),rf(0),rf(1),rf(1),rf(1)]; De=5; q=sp.Rational(11,2); m2=De*(De-3)
def metric(Q):
    g=sp.zeros(4); g[0,0]=-sp.exp(2*s)*Q[0]/z**2; g[1,1]=Q[1]/z**2; g[2,2]=Q[2]/z**2/(1-z**2); g[1,2]=g[2,1]=Q[3]/z**2; g[3,3]=(1-z**2)*Q[4]/z**2; return g
def chris(g):
    gi=g.inv(); return [[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)],gi
g=metric(Q); G,gi=chris(g); Gb,_=chris(metric([1,1,1,0,1])); sd=sp.sqrt(-g.det())
sub={s:s0,z:z0}; ev=lambda e: sp.N(sp.sympify(e).subs(sub),30)
# Ricci via log-det formula (different from the code's)
ld=sp.log(-g.det())/2
Ric=sp.Matrix(4,4,lambda b,d: sum(sp.diff(G[a][b][d],X[a]) for a in range(4))-sp.diff(ld,X[b],X[d])+sum(G[a][b][d]*sp.diff(ld,X[a]) for a in range(4))-sum(G[a][b][e]*G[e][a][d] for a in range(4) for e in range(4)))
xi=[sum(gi[c,d]*(G[a][c][d]-Gb[a][c][d]) for c in range(4) for d in range(4)) for a in range(4)]
xl=[sum(g[a,b]*xi[b] for b in range(4)) for a in range(4)]
nab=lambda a,b: sp.diff(xl[b],X[a])-sum(G[e][a][b]*xl[e] for e in range(4))
A=[sp.exp(s)*Q[5],0,0,0]; Phi=z**(De-1)*Q[6]
F=sp.Matrix(4,4,lambda a,b: sp.diff(A[b],X[a])-sp.diff(A[a],X[b])); Fu=gi*F*gi.T
F2=sum(F[a,b]*Fu[a,b] for a in range(4) for b in range(4)); FF=F*gi*F.T
D=[sp.diff(Phi,x)-sp.I*q*A[i]*Phi for i,x in enumerate(X)]; Dc=[sp.diff(Phi,x)+sp.I*q*A[i]*Phi for i,x in enumerate(X)]
def E(a,b): return Ric[a,b]+3*g[a,b]-(nab(a,b)+nab(b,a))/2-2*(FF[a,b]-g[a,b]*F2/4)-2*(D[a]*Dc[b]+Dc[a]*D[b])-2*m2*g[a,b]*Phi**2
mx=sum(sp.diff(sd*Fu[a,0],X[a]) for a in range(4))/sd   # nabla_a F^{a t}
mxl=mx*g[0,0]-2*q**2*A[0]*Phi**2
kg=sum(sp.diff(sd*gi[a,b]*sp.diff(Phi,X[b]),X[a]) for a in range(4) for b in range(4))/sd-q**2*A[0]**2*gi[0,0]*Phi-m2*Phi
o=1-z**2
ex=[-E(0,0)*z**2,E(1,1)*z**2,E(2,2)*o*z**2,E(1,2)*z**2,E(3,3)/o*z**2,mxl,kg/z**(De-1)]
ex=[float(sp.re(ev(e))) for e in ex]
v=np.zeros((6,7,1))
for f in range(7):
    for k,e in enumerate([Q[f],sp.diff(Q[f],z),sp.diff(Q[f],s),sp.diff(Q[f],z,2),sp.diff(Q[f],z,s),sp.diff(Q[f],s,2)]): v[k,f,0]=float(ev(e))
out,_=eqs(np.array([float(z0)]),v,float(q),De)
for a,b in zip(ex,out[:,0]): print('%.12f %.12f  diff %.1e'%(a,b,a-b))
