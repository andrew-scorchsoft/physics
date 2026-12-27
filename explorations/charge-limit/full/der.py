import sympy as sp
t,s,r,p=sp.symbols('t s r p'); q,m2=sp.symbols('q m2')
N,M,S,h,f=[sp.Function(x)(r) for x in 'NMShf']
X=[t,s,r,p]; g=sp.diag(-N**2*sp.exp(-2*s),M**2,1,S**2); gi=g.inv(); A=[h*sp.exp(-s),0,0,0]
G=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Ric=lambda a,b:sum(sp.diff(G[c][a][b],X[c])-sp.diff(G[c][a][c],X[b])+sum(G[c][c][d]*G[d][a][b]-G[c][b][d]*G[d][a][c] for d in range(4)) for c in range(4))
F=sp.Matrix(4,4,lambda a,b:sp.diff(A[b],X[a])-sp.diff(A[a],X[b]))
FF=F*gi*F.T; F2=sum(gi[a,a]*FF[a,a] for a in range(4))
dph=[0,0,sp.diff(f,r),0]
def E(a,b): return sp.simplify(Ric(a,b)+3*g[a,b]-2*FF[a,b]+g[a,b]*F2/2-2*m2*g[a,b]*f**2-4*dph[a]*dph[b]-4*q**2*A[a]*A[b]*f**2)
N2,M2,S2=[sp.diff(x,r,2) for x in (N,M,S)]
sol=sp.solve([E(0,0),E(1,1),E(3,3)],[N2,M2,S2],dict=True)[0]
for k,v in sol.items(): print(k,'=',sp.simplify(v))
print('rs',E(1,2)); print('rr',sp.simplify(E(2,2).subs(sol)))
