# checks of analytic thresholds: near-horizon m_eff^2, Lifshitz condition, probe ratio of the scale-invariant solution
import numpy as np, sympy as sp
De,r,q=sp.symbols('De r q',positive=True); m2=De*(De-3)
print('m_eff^2=0 radius at q=De:', sp.solve(sp.Eq(m2*(1+6*r**2),De**2*(1+3*r**2)),r**2))
print('planar BF at q=De: De^2-6De+3=0 ->',sp.solve(De**2-6*De+3,De))
# Lifshitz ansatz check: ds2=L0^2(-rho^2z dt^2+rho^2 dx^2+drho^2/rho^2), A=alpha L0 rho^z dt, Phi=phi const
z,L0,al,ph=sp.symbols('z L0 al ph',positive=True); t,x,y,rho=X=sp.symbols('t x y rho',positive=True)
g=sp.diag(-L0**2*rho**(2*z),L0**2*rho**2,L0**2*rho**2,L0**2/rho**2); gi=g.inv(); A=[al*L0*rho**z,0,0,0]
G=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Ric=sp.Matrix(4,4,lambda b,d:sum(sp.diff(G[a][b][d],X[a])-sp.diff(G[a][b][a],X[d])+sum(G[a][a][e]*G[e][b][d]-G[a][d][e]*G[e][b][a] for e in range(4)) for a in range(4)))
F=sp.zeros(4,4); F[3,0]=sp.diff(A[0],rho); F[0,3]=-F[3,0]; F2=sum(F[a,b]**2*gi[a,a]*gi[b,b] for a in range(4) for b in range(4)); M=sp.symbols('M2',positive=True)
E=[sp.simplify((Ric[a,a]+3*g[a,a]-2*(sum(F[a,c]**2*gi[c,c] for c in range(4))-g[a,a]*F2/4)-2*M*g[a,a]*ph**2-(4*q**2*A[0]**2*ph**2 if a==0 else 0))/g[a,a]) for a in (0,1,3)]
sg=L0**4*rho**(z+1); mx=sp.simplify(sp.diff(sg*F[3,0]*gi[0,0]*gi[3,3],rho)/sg*g[0,0]-2*q**2*A[0]*ph**2); kg=sp.simplify(M+q**2*A[0]**2*gi[0,0])
s=sp.solve([kg,sp.simplify(mx/A[0]),E[1]-E[2]],[al,ph,M],dict=True); s=[k for k in s if k]; print('Lifshitz:',s); 
for k in s: print(' m^2/q^2 =',sp.simplify(k[M]/q**2) if M in k else '', 'other eqs', [sp.simplify(e.subs(k)) for e in E])
la=np.linspace(1.01,50,200000); print('scale-inv ratio lapse/A min',(la/np.sqrt((la-1)*(la+3))).min(),'at lambda',la[(la/np.sqrt((la-1)*(la+3))).argmin()], ' max strength',(np.sqrt((la-1)*(la+3))/la**2).max(), la[(np.sqrt((la-1)*(la+3))/la**2).argmax()])
