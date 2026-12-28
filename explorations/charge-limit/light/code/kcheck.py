# independent check of kret(): Riemann from a symbolic metric with random polynomial fields
import sympy as sp, numpy as np, random, itertools
from pde_orig import eqs,kret
random.seed(5); t,s,z,ph=X=sp.symbols('t s z phi'); s0,z0=sp.Rational(0),sp.Rational(41,100); r=lambda:sp.Rational(random.randint(-20,20),60)
rf=lambda c:c+r()+sum(r()*(s-s0)**i*(z-z0)**j for i in range(3) for j in range(3) if 0<i+j<=2)
Q=[rf(c) for c in (1,1,1,0,1,1,1)]; g=sp.zeros(4); g[0,0]=-sp.exp(2*s)*Q[0]/z**2; g[1,1]=Q[1]/z**2; g[2,2]=Q[2]/z**2/(1-z**2); g[1,2]=g[2,1]=Q[3]/z**2; g[3,3]=(1-z**2)*Q[4]/z**2
# lower-index formula: R_abcd = 1/2(g_ad,bc+g_bc,ad-g_ac,bd-g_bd,ac)+g_ef(G^e_bc G^f_ad-G^e_bd G^f_ac)
sub={s:s0,z:z0}; N=lambda e:float(sp.N(sp.sympify(e).subs(sub),20)); G0=np.array([[N(g[a,b]) for b in range(4)] for a in range(4)])
d1=np.array([[[N(sp.diff(g[a,b],X[c])) for c in range(4)] for b in range(4)] for a in range(4)]); d2=np.array([[[[N(sp.diff(g[a,b],X[c],X[d])) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)])
gi=np.linalg.inv(G0); L=.5*(d1+d1.transpose(0,2,1)-d1.transpose(2,0,1)); Gm=np.einsum('ad,dbc->abc',gi,L)
R=np.zeros((4,)*4)
for a,b,c,d in itertools.product(range(4),repeat=4): R[a,b,c,d]=.5*(d2[a,d,b,c]+d2[b,c,a,d]-d2[a,c,b,d]-d2[b,d,a,c])+np.einsum('ef,e,f',G0,Gm[:,b,c],Gm[:,a,d])-np.einsum('ef,e,f',G0,Gm[:,b,d],Gm[:,a,c])
K=np.einsum('abcd,ae,bf,cg,dh,efgh',R,gi,gi,gi,gi,R)
v=np.zeros((6,7,1))
for f in range(7):
    for k,e in enumerate([Q[f],sp.diff(Q[f],z),sp.diff(Q[f],s),sp.diff(Q[f],z,2),sp.diff(Q[f],z,s),sp.diff(Q[f],s,2)]): v[k,f,0]=N(e)
print(K,kret(eqs(np.array([float(z0)]),v,2.,2)[1])[0])
