# independent checks: constraint propagation, throat fixed point, formula (2), crossing, limit
from sympy import *
s=symbols('s'); q,m,r,D=symbols('q m r D',positive=True)
R,a,b,e,f=[Function(n)(s) for n in 'Rabef']
rp=R.diff(s); fp=f.diff(s)
Rpp=-2*R*(fp**2+b**2*f**2)+a*rp
ap=3-2*m**2*f**2+4*b**2*f**2+e**2-2*a*rp/R-a**2
ep=2*q*b*f**2-2*rp/R*e
bp=q*e-a*b
fpp=(m**2-b**2)*f-(a+2*rp/R)*fp
C=2*R*rp*a+rp**2+R**2*e**2+2*m**2*R**2*f**2-2*b**2*R**2*f**2-2*R**2*fp**2-1-3*R**2
dC=C.diff(s).subs({R.diff(s,2):Rpp,f.diff(s,2):fpp}).subs({a.diff(s):ap,b.diff(s):bp,e.diff(s):ep})
print("dC factor:",factor(simplify(dC)), " C-multiple:", simplify(dC/C) if simplify(dC/C).is_polynomial() else '')
k2=6+1/r**2;E2=3+1/r**2
print("throat a'=",simplify(3+E2-k2)," C=",simplify(r**2*E2-1-3*r**2))
nu2=Rational(1,4)+m**2/k2-q**2*E2/k2**2
print("limit",limit(nu2,r,oo).factor()," crossing",solve(2*D*(D-3)+3-D**2,D)," ratio limit",limit(sqrt(2*D*(D-3)+3)/D,D,oo))
x=symbols('x'); print("quadratic in x=r^-2:",collect(expand(simplify(nu2.subs(r,1/sqrt(x))*(6+x)**2)),x))
# full Einstein tensor check of a', R'' via metric
t,th,ph=symbols('t th ph'); N,RR,A,F=[Function(n)(s) for n in ('N','RR','A','F')]
X=[t,s,th,ph]; g=diag(-N**2,1,RR**2,RR**2*sin(th)**2); gi=g.inv()
G=[[[sum(gi[i,l]*(g[l,j].diff(X[k])+g[l,k].diff(X[j])-g[j,k].diff(X[l])) for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
def Ric(j,k): return simplify(sum(G[i][j][k].diff(X[i])-G[i][j][i].diff(X[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(4)) for i in range(4)))
F2=-2*A.diff(s)**2/N**2
# vary action by hand: R_ab=-3g+2(F_a^cF_bc-gF2/4)+4 D_aF D_bF (real)+2m^2 g F^2 ; D_t = -iqA
Tt=-3*g[0,0]+2*(A.diff(s)**2-g[0,0]*F2/4)+4*q**2*A**2*F**2+2*m**2*g[0,0]*F**2
Ts=-3+2*(-A.diff(s)**2/N**2-F2/4)+4*F.diff(s)**2+2*m**2*F**2
Th=-3*RR**2+2*(-RR**2*F2/4)+2*m**2*RR**2*F**2
Et=simplify(Ric(0,0)-Tt); Es=simplify(Ric(1,1)-Ts); Eh=simplify(Ric(2,2)-Th)
sub={RR.diff(s,2):-2*RR*(F.diff(s)**2+q**2*A**2/N**2*F**2)+N.diff(s)/N*RR.diff(s),
     N.diff(s,2):N*(3-2*m**2*F**2+4*q**2*A**2/N**2*F**2+A.diff(s)**2/N**2-2*N.diff(s)/N*RR.diff(s)/RR)}
print("Rtt:",simplify(Et.subs(sub))," Rss:",simplify(Es.subs(sub)))
CC=2*RR*RR.diff(s)*N.diff(s)/N+RR.diff(s)**2+RR**2*A.diff(s)**2/N**2+2*m**2*RR**2*F**2-2*q**2*A**2/N**2*RR**2*F**2-2*RR**2*F.diff(s)**2-1-3*RR**2
print("Rthth + constraint:",simplify(Eh.subs(sub)+CC), simplify(Eh.subs(sub)-CC))
