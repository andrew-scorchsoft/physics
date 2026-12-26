"""Referee check: derive the O(alpha) scalar equation on Schwarzschild from the action and compare with the printed V21 of 2410.10973.
delta(box) phibar and delta(Gauss-Bonnet) are computed from the metric perturbation; h is put on the GR mass shell with Zerilli's psi.
Expect: linearised Ricci zero to 1e-28, and derived/printed = 1. Needs sympy, about 40 s.
"""
import sympy as sp
Jp,xp,wp=sp.symbols('J x w',positive=True)
def printed():
    J,x=Jp,xp; A=1-1/x; La=(J-2)*x+3; L=sp.log(1+3/((J-2)*x))
    VP=A/(x**3*La**2)*((J-2)**2*J*x**3+3*(J-2)**2*x**2+9*(J-2)*x+9)
    V0=A*(J/x**2+1/x**3)
    V21a=2*A*(x+2)/x**3  # *w
    V21b=A/(162*x**7*La**2)*(-6*(J-2)**2*(8*J**3-12*J**2-21*J+53)*x**5+162*(J-2)**2*(3*J**2-7*J+1)*x**4+9*(356*J**3-1971*J**2+3684*J-2332)*x**3+54*(227*J**2-1211*J+1532)*x**2+729*(52*J-147)*x+46656)+2*(2*J-7)*A/(81*x**2*La**2)*(-J**2+J+2)**2*(2*(J-2)*x+3)*L
    fK1=1/(54*x**4)*(2*(2*J**3-9*J**2+3*J+14)*x**3-3*(2*J**2-5*J+2)*x**2+3*(4*J-5)*x-108)-(J-2)**2*(2*J**2-5*J-7)*L/81
    return V21a,V21b,fK1,V0,VP
V21a,V21b,fK1,V0p,VPp=printed()
t,r,th,ph=X=sp.symbols('t r theta varphi'); ep,om,J=sp.symbols('epsilon omega J')
A=1-1/r; E=sp.exp(-sp.I*om*t); Y=sp.Function('Y')(th)
H0,H1,H2,K,F=[sp.Function(n)(r) for n in('H0','H1','H2','K','F')]
g0=sp.diag(-A,1/A,r**2,r**2*sp.sin(th)**2)
h=sp.Matrix([[A*H0,H1,0,0],[H1,H2/A,0,0],[0,0,r**2*K,0],[0,0,0,r**2*sp.sin(th)**2*K]])*E*Y
gi0=g0.inv(); gi1=-gi0*h*gi0
D=sp.diff; R4=range(4)
def lin(e0,e1): return (e0,e1)
def chrl(g): return [[[ (D(g[d,b],X[c])+D(g[d,c],X[b])-D(g[b,c],X[d]))/2 for c in R4] for b in R4] for d in R4]
c0=chrl(g0); c1=chrl(h)
G0=[[[sum(gi0[a,d]*c0[d][b][c] for d in R4) for c in R4] for b in R4] for a in R4]
G1=[[[sum(gi0[a,d]*c1[d][b][c]+gi1[a,d]*c0[d][b][c] for d in R4) for c in R4] for b in R4] for a in R4]
Yr={D(Y,th,2):-J*Y-sp.cos(th)/sp.sin(th)*D(Y,th)}
Yr3={D(Y,th,3):D(-J*Y-sp.cos(th)/sp.sin(th)*D(Y,th),th)}
def red(e): return e/E
def R(a,b,c,d):
    z=D(G0[a][d][b],X[c])-D(G0[a][c][b],X[d])+sum(G0[a][c][e]*G0[e][d][b]-G0[a][d][e]*G0[e][c][b] for e in R4)
    o=D(G1[a][d][b],X[c])-D(G1[a][c][b],X[d])+sum(G1[a][c][e]*G0[e][d][b]+G0[a][c][e]*G1[e][d][b]-G1[a][d][e]*G0[e][c][b]-G0[a][d][e]*G1[e][c][b] for e in R4)
    return z,o
RR={(a,b,c,d):R(a,b,c,d) for a in R4 for b in R4 for c in R4 for d in R4 if c<d}
def Rm(a,b,c,d):
    if c==d: return (0,0)
    if c<d: return RR[a,b,c,d]
    q=RR[a,b,d,c]; return (-q[0],-q[1])
Ric1=sp.Matrix(4,4,lambda b,d:red(sum(Rm(a,b,a,d)[1] for a in R4)))
# mixed R^{ab}_{ab}
dG=0
for a in R4:
  for b in R4:
    if a==b: continue
    z=sum(gi0[b,e]*Rm(a,e,a,b)[0] for e in R4); o=sum(gi0[b,e]*Rm(a,e,a,b)[1]+gi1[b,e]*Rm(a,e,a,b)[0] for e in R4)
    dG+=2*2*z*o      # G=R^{ab}_{cd}R^{cd}_{ab}; delta = 2*sum, ordered pairs count (ab)(cd=ab,ba)
dG=red(dG)
# bg check G0=12/r^6
# box pieces
p1=(6*r**2+3*r+2)/(6*r**3)
sg0=r**2*sp.sin(th); tr=sum(gi0[i,i]*h[i,i] for i in R4)
dbox=sum(D(sg0*(gi1[i,1]+gi0[i,1]*tr/2)*D(p1,r),X[i]) for i in R4)/sg0 - tr/2*(D(r**2*A*D(p1,r),r)/r**2)
dbox=red(dbox)
print('bg:',sp.simplify(D(r**2*A*D(p1,r),r)/r**2+12/r**6/4),flush=True)
# on shell in terms of psi, psi_* 
P,Q=sp.symbols('P Q')  # psi, dpsi/dr*
VP=A/(r**3*((J-2)*r+3)**2)*((J-2)**2*J*r**3+3*(J-2)**2*r**2+9*(J-2)*r+9)
lam=(J-2)/2; M=sp.Rational(1,2)
a1=(6*M**2+3*lam*M*r+lam*(lam+1)*r**2)/(r**2*(lam*r+3*M)); b1=(lam*r**2-3*lam*M*r-3*M**2)/((r-2*M)*(lam*r+3*M))
def dr(e): return D(e,r)+D(e,P)*Q/A+D(e,Q)*(VP-om**2)*P/A
Ks=a1*P+Q; H1s=-sp.I*om*(b1*P+r/A*Q)
H=sp.Function('Hx')(r)
# get H0=H2 from R_{r theta},R_{t theta}
def sub(e,Hh):
    m={}
    for f,v in ((H0,Hh),(H2,Hh),(K,Ks),(H1,H1s)):
        d1=dr(v); d2=dr(d1); m[D(f,r,2)]=d2; m[D(f,r)]=d1; m[f]=v
    e=e.subs({k:v for k,v in m.items() if k.is_Derivative and k.derivative_count==2}).subs({k:v for k,v in m.items() if k.is_Derivative and k.derivative_count==1})
    return e.subs({k:v for k,v in m.items() if not k.is_Derivative})

th0=sp.Rational(7,10); y0,y1=sp.symbols('y0 y1')
YF=[y0,y1]; 
def ynum(e):
    e=e.doit()
    Y2=-J*Y-sp.cos(th)/sp.sin(th)*D(Y,th); Y3=D(Y2,th).subs(D(Y,th,2),Y2)
    for n in (4,3,2):
        rep=Y2 if n==2 else Y3 if n==3 else D(Y3,th).subs(D(Y,th,2),Y2)
        e=e.subs(D(Y,th,n),rep)
    return e.subs(D(Y,th),y1).subs(Y,y0)
Hs=sp.symbols('Hs')
e2=ynum(Ric1[0,2]).subs(H2,H0).subs({D(H1,r):dr(H1s),D(K,r):dr(Ks)}).subs({H1:H1s,K:Ks,H0:Hs}).subs(t,0)
Hsol=sp.together(-e2.subs(Hs,0)/sp.expand(e2.subs({P:0,Q:0})).coeff(Hs)) if e2.has(Hs) else None
if Hsol is None:
    e2=ynum(Ric1[0,1]).subs(H2,H0); raise SystemExit('t-theta lacks H')
Hsol=sp.simplify(Hsol)
c2=sp.simplify(ynum(Ric1[0,2]).subs(H1,0).doit().subs(K,0).doit()); print('Rtth H part',c2)
def num(e,rv,Jv,ov): 
    q=sub(ynum(e),Hsol).subs(t,0).subs({r:rv,J:Jv,om:ov,th:th0})
    return sp.expand(sp.N(q,30))
rv,Jv,ov=sp.Rational(7,3),20,sp.Rational(6,5)
for (i,j) in [(0,0),(0,1),(1,1),(1,2),(2,2),(3,3),(0,2)]: print('Ric',i,j,sp.N(num(Ric1[i,j],rv,Jv,ov).as_coefficients_dict() and max([abs(complex(v)) for v in num(Ric1[i,j],rv,Jv,ov).as_coefficients_dict().values()]+[0]),5))
print('psi_paper/psi',sp.simplify((-r**2*Ks+sp.I*A*r*H1s/om)/((J-2)*r+3)))
for rv,Jv in ((sp.Rational(7,3),20),(sp.Rational(3,2),110),(5,110)):
    q=num((dbox+dG/4),rv,Jv,ov)*rv*(1-1/sp.Integer(1)/rv)
    q=sp.expand(q.subs(y1,0).subs(y0,1)); aP,bQ=complex(q.coeff(P)),complex(q.coeff(Q))
    # F''+(w2-V0)F = -alpha(aP psi + bQ psi_*). G=F+alpha k f psi: kills psi_* if 2 k f_* = bQ
    f=fK1.subs(Jp,Jv); As=1-1/xp; f1=As*sp.diff(f,xp); f2=As*sp.diff(f1,xp)
    sb={xp:rv,Jp:Jv,wp:ov**2}
    F1,F2,F0=[complex(sp.N(z.subs(sb),25)) for z in (f1,f2,f)]
    print('r',rv,'J',Jv,'psi_* coeff',bQ,'2 f_*',2*F1,'ratio',bQ/(2*F1))
    k=bQ/(2*F1); dV=complex(sp.N((VPp-V0p).subs(sb),25)); 
    V21mine=-aP+k*F2+k*F0*dV   # G''+(w2-V0)G = alpha*V21*psi
    pr=complex(sp.N((V21a*wp+V21b).subs(sb),25)); print('   V21 derived',-2*V21mine.real,' printed',pr.real)   # -2: psi here = -2 psi_paper
