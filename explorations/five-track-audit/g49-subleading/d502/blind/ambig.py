import sympy as sp
w=sp.symbols('w0 w1'); b=sp.symbols('b0 b1'); F=sp.symbols('F1:4')
N=b[0]*w[1]-b[1]*w[0]
M00=b[0]*w[0];M11=b[1]*w[1];M01=(b[0]*w[1]+b[1]*w[0])/2
M=[M00-M11,sp.I*(M00+M11),-2*M01]   # Euclidean: M.M=N^2
assert sp.expand(sum(m**2 for m in M)-N**2)==0
X=list(w)+list(b)
def dw(A): # omega.dA = eps^{ab}(d_{w_a}A_{b_b}-d_{b_b}A_{w_a})
    return sp.factor(sum(s*(sp.diff(A[2+j],w[i])-sp.diff(A[i],b[j])) for i,j,s in((0,1,1),(1,0,-1))))
A=[-b[1]/(2*N),b[0]/(2*N),-w[1]/(2*N),w[0]/(2*N)]
print('omega.dA=',dw(A),' *N =',sp.simplify(dw(A)*N))
cr=lambda u,v:[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]
al=[sum(F[k]*cr(M,[sp.diff(m,x) for m in M])[k] for k in range(3))/N**3 for x in X]
T=[w[0],w[1],-b[0],-b[1]]; assert sp.simplify(sum(t*a for t,a in zip(T,al)))==0
r=sp.simplify(dw(al)*N**3/sum(f*m for f,m in zip(F,M))); print('omega.d(alpha) * N^3/(F.M) =',r)
assert r!=0 and r.is_number
