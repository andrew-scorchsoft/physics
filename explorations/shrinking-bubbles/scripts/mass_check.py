"""Checks the mass identities of PROOF.md section 3, straight from the 5D vacuum equations.
5D metric: -W^2 du dv + r^2 dOmega^2 + f^2 dphi^2 ; S = r sqrt f ; M = (S/2)(1 + 4 S_u S_v/(f W^2))."""
import sympy as sp
u,v,th,ph=sp.symbols('u v theta phi'); W,r,f=[sp.Function(n)(u,v) for n in 'Wrf']
x=[u,v,th,sp.Symbol('p2'),ph]
g=sp.Matrix(5,5,lambda i,j:0); g[0,1]=g[1,0]=-W**2/2; g[2,2]=r**2; g[3,3]=r**2*sp.sin(th)**2; g[4,4]=f**2
gi=g.inv(); n=5
G=[[[sum(gi[i,l]*(g[l,j].diff(x[k])+g[l,k].diff(x[j])-g[j,k].diff(x[l])) for l in range(n))/2 for k in range(n)] for j in range(n)] for i in range(n)]
def ric(j,k): return sp.simplify(sum(G[i][j][k].diff(x[i])-G[i][j][i].diff(x[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(n)) for i in range(n)))
Rc={(i,j):ric(i,j) for i,j in[(0,0),(0,1),(1,1),(2,2),(4,4)]}
sol=sp.solve([Rc[0,0],Rc[1,1],Rc[2,2],Rc[4,4]],[r.diff(u,2),r.diff(v,2),r.diff(u,v),f.diff(u,v)],dict=True)[0]
S=r*sp.sqrt(f); M=S/2*(1+4*S.diff(u)*S.diff(v)/(f*W**2))
def on(e): return sp.simplify(sp.expand(e.doit()).subs(sol))
Mv=on(M.diff(v)); Mu=on(M.diff(u))
print('M_v identity:',sp.simplify(Mv+sp.Rational(3,2)*S**2*S.diff(u)*(f.diff(v)/f)**2/(f*W**2)))
print('M_u identity:',sp.simplify(Mu+sp.Rational(3,2)*S**2*S.diff(v)*(f.diff(u)/f)**2/(f*W**2)))
# time-symmetric version: dl^2 + r^2 dOmega + f^2 dphi^2 with zero scalar curvature
l=sp.Symbol('l'); R,F=[sp.Function(n)(l) for n in 'RF']
Q=R*sp.sqrt(F); m=Q/2*(1-Q.diff(l)**2/F)
F2=-(2*R.diff(l)/R*F.diff(l)+(2*R.diff(l,2)/R-(1-R.diff(l)**2)/R**2)*F)
print("static M' identity:",sp.simplify(m.diff(l).subs(F.diff(l,2),F2)-sp.Rational(3,8)*Q**2*Q.diff(l)*F.diff(l)**2/F**3))
