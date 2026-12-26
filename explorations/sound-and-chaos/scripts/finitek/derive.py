"""Static momentum-k scalar-channel perturbations, n=2, isotropic (Newtonian) gauge, l=log b.
ds2=-(f/b^2)(1+2 e al c)dt2+(1-2 e al c)dl2/(q^2 f)+(1+2 e chi c)(dx2+dy2)/b^2, A_t=A+e a c, phi+e p c, c=cos kx."""
import sympy as sp
t,l,x,y,e,k=sp.symbols('t l x y e k');X=[t,l,x,y]
f,q,A,ph,al,ch,a,p=[sp.Function(s)(l) for s in('f','q','A','ph','al','ch','a','p')]
U0,U1,U2,Z0,Z1,Z2=sp.symbols('U0 U1 U2 Z0 Z1 Z2')
c=sp.cos(k*x);b=sp.exp(l)
g=sp.diag(-f/b**2*(1+2*e*al*c),(1-2*e*al*c)/(q**2*f),(1+2*e*ch*c)/b**2,(1+2*e*ch*c)/b**2)
gi=sp.diag(*[1/g[i,i] for i in range(4)])
L1=lambda z:sp.series(z,e,0,2).removeO() 
def lin(z):
    z0=z.subs(e,0);z1=sp.diff(z,e).subs(e,0);return z0,z1
G=[[[sum(gi[i,m]*(sp.diff(g[m,j],X[r])+sp.diff(g[m,r],X[j])-sp.diff(g[j,r],X[m])) for m in(i,))/2 for r in range(4)] for j in range(4)] for i in range(4)]
def Ric(j,r):return sum(sp.diff(G[i][j][r],X[i])-sp.diff(G[i][j][i],X[r])+sum(G[i][i][m]*G[m][j][r]-G[i][r][m]*G[m][j][i] for m in range(4)) for i in range(4))
At=A+e*a*c;P=ph+e*p*c;U=U0+e*U1*p*c;Z=Z0+e*Z1*p*c
Fl,Fx=sp.diff(At,l),sp.diff(At,x)    # F_{lt}, F_{xt}
F2=2*gi[0,0]*(gi[1,1]*Fl**2+gi[2,2]*Fx**2)
FF={(0,0):gi[1,1]*Fl**2+gi[2,2]*Fx**2,(1,1):gi[0,0]*Fl**2,(2,2):gi[0,0]*Fx**2,(1,2):gi[0,0]*Fl*Fx,(3,3):0}
def E(i,j):return Ric(i,j)-sp.diff(P,X[i])*sp.diff(P,X[j])/2-g[i,j]*U/2-Z*(FF[(i,j)]-g[i,j]*F2/4)/2
res={}
for ij in((0,0),(1,1),(2,2),(3,3),(1,2)):
    z0,z1=lin(E(*ij));res[ij]=(sp.simplify(z0),sp.simplify(z1/(sp.sin(k*x) if ij==(1,2) else 1)))
sg=sp.sqrt(-g.det()) if False else sp.exp(-3*l)/q*(1+2*e*ch*c)
mx=sp.diff(sg*Z*gi[0,0]*gi[1,1]*Fl,l)+sp.diff(sg*Z*gi[0,0]*gi[2,2]*Fx,x)
sc=(sp.diff(sg*gi[1,1]*sp.diff(P,l),l)+sp.diff(sg*gi[2,2]*sp.diff(P,x),x))/sg-(U1+e*U2*p*c)-(Z1+e*Z2*p*c)*F2/4
res['mx']=tuple(sp.simplify(v) for v in lin(mx));res['sc']=tuple(sp.simplify(v) for v in lin(sc))
import pickle;pickle.dump({str(i):(sp.srepr(v[0]),sp.srepr(v[1])) for i,v in res.items()},open('eqs.pkl','wb'))
print('xx-yy:',sp.simplify(sp.expand_trig(sp.expand(res[(2,2)][1]-res[(3,3)][1]))))
for i,v in res.items():print(i,'\n BG',v[0],'\n LIN',v[1])
