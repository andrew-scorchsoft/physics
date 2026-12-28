"""Referee 4. The three exact equations on a null cone, tested on a random metric.   Run: python referee-4-equations.py   (a few seconds)
Metric near a null sheet v = 0:  ds2 = -2 du dv + F dv2 + gam_AB (dx^A - c^A dv)(dx^B - c^B dv),  every function a random polynomial.
l = d/du (affine), k = d/dv + c + (F/2) d/du, l.k = -1, omega_A = -k.D_A l.  No small-wave expansion, no field equations, exact rationals.
Each combination must be 0. The flipped signs show that the test can fail."""
import sympy as sp, random
random.seed(5)
u,v,x,y=X=sp.symbols('u v x y'); Q=sp.Rational
def poly(c0):
    return c0+sum(Q(random.randint(-5,5),7)*a for a in X)+sum(Q(random.randint(-5,5),11)*a*b for i,a in enumerate(X) for b in X[i:])
gam=sp.Matrix([[poly(3),0],[0,poly(2)]]); gam[0,1]=gam[1,0]=poly(Q(1,3)); c=[poly(Q(1,5)),poly(Q(-1,4))]; F=poly(Q(1,2))
g=sp.zeros(4); g[0,1]=g[1,0]=-1; g[1,1]=F+sum(gam[i,j]*c[i]*c[j] for i in(0,1) for j in(0,1))
for i in (0,1):
    g[1,2+i]=g[2+i,1]=-sum(gam[i,j]*c[j] for j in(0,1))
    for j in (0,1): g[2+i,2+j]=gam[i,j]
pt={u:0,v:0,x:0,y:0}; at=lambda e: sp.nsimplify(sp.sympify(e).subs(pt))
# curvature at the point from exact derivatives of g
g0=g.subs(pt); gi=g0.inv(); d1=[g.diff(a).subs(pt) for a in X]; d2=[[g.diff(a,b).subs(pt) for b in X] for a in X]
R4=range(4)
G=[[[sum(gi[a,d]*(d1[c_][d,b]+d1[b][d,c_]-d1[d][b,c_]) for d in R4)/2 for c_ in R4] for b in R4] for a in R4]
Gl=[[[ (d1[c_][d,b]+d1[b][d,c_]-d1[d][b,c_])/2 for c_ in R4] for b in R4] for d in R4]
def riem(a,b,c_,d): return (d2[b][c_][a,d]+d2[a][d][b,c_]-d2[a][c_][b,d]-d2[b][d][a,c_])/2+sum(Gl[e][b][c_]*G[e][a][d]-Gl[e][b][d]*G[e][a][c_] for e in R4)
Ric=sp.Matrix(4,4,lambda b,d: sum(gi[a,c_]*riem(a,b,c_,d) for a in R4 for c_ in R4)); Rs=sum(gi[a,b]*Ric[a,b] for a in R4 for b in R4)
gA=gam.inv(); Y=(x,y); I=(0,1)
# omega_A = -k_b Gamma^b_{A u};  Gamma_{d,Au} = (d_u g_dA + d_A g_du - d_d g_Au)/2 ; k^d
k=[F/2,1,c[0],c[1]]
GAu=lambda d,A: (sp.diff(g[d,2+A],u)+sp.diff(g[d,0],Y[A])-sp.diff(g[2+A,0],X[d]))/2
om=[sp.together(-sum(k[d]*GAu(d,A) for d in R4)) for A in I]
dg=gam.diff(u); th=sum(gA[i,j]*dg[i,j] for i in I for j in I)/2
sig=dg/2-gam*th/2
Lc=sp.Matrix(2,2,lambda i,j: sum(c[m]*sp.diff(gam[i,j],Y[m])+gam[m,j]*sp.diff(c[m],Y[i])+gam[i,m]*sp.diff(c[m],Y[j]) for m in I))
thk=sum(gA[i,j]*(gam.diff(v)+Lc+F/2*dg)[i,j] for i in I for j in I)/2
C=[[[sum(gA[a,d]*(sp.diff(gam[d,b],Y[c_])+sp.diff(gam[d,c_],Y[b])-sp.diff(gam[b,c_],Y[d])) for d in I)/2 for c_ in I] for b in I] for a in I]
sm=gA*sig        # sigma^B_A
divs=[sum(sp.diff(sm[B,A],Y[B]) for B in I)+sum(C[B][D][B]*sm[D,A] for B in I for D in I)-sum(C[D][A][B]*sm[B,D] for B in I for D in I) for A in I]
rt=sp.sqrt(gam.det()); divom=sum(sp.diff(rt*sum(gA[A,B]*om[B] for B in I),Y[A]) for A in I)/rt
R2=2*sum(gam[0,m]*(sp.diff(C[m][1][1],x)-sp.diff(C[m][1][0],y)+sum(C[m][0][e]*C[e][1][1]-C[m][1][e]*C[e][1][0] for e in I)) for m in I)/gam.det()
ss=sum((sm*sm)[i,i] for i in I); o2=sum(gA[i,j]*om[i]*om[j] for i in I for j in I)
l=[1,0,0,0]; k0=[at(q) for q in k]
Rll=Ric[0,0]; Glk=sum(k0[b]*(Ric[0,b]-Rs*g0[0,b]/2) for b in R4)
print('Raychaudhuri   : th_u + th^2/2 + |sig|^2 + R_ll                      =',at(sp.diff(th,u)+th**2/2+ss)+Rll)
T=[(at(sp.diff(om[A],u)+th*om[A]),at(divs[A]-sp.diff(th,Y[A])/2),Ric[0,2+A]) for A in I]
for t in T: print('twist          : om_u + th om + (div sig - D th/2) - R_lA             =',t[0]+t[1]-t[2],'   sign of div sig flipped:',sp.N(t[0]-t[1]-t[2],4))
P=at(sp.diff(thk,u)+th*thk+R2/2-o2); q=at(divom)
print('cross-focusing : thk_u + th thk + Rsph/2 - |om|^2 - div om - G_lk      =',P-q-Glk,'   sign of div om flipped:',sp.N(P+q-Glk,4))
print('With G_ab = -Lam g_ab, G_lk = +Lam. Swapping om -> -om gives the signs used in referee-3.md; only the relative sign matters.')
