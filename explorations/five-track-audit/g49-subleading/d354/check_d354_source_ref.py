import sympy as s
# ASD symbols in orientation 0123, η_{0j}=-δ_{cj}, η_{ij}=ε_{cij} (or overall opposite)
eta=[]
for c in range(3):
    T=s.zeros(4)
    for i in range(4):
      for j in range(4):
        if i==0 and j>0:T[i,j]=-int(c==j-1)
        elif j==0 and i>0:T[i,j]=int(c==i-1)
        elif i>0 and j>0:T[i,j]=s.LeviCivita(c,i-1,j-1)
    eta.append(T)
k=s.Matrix(s.symbols('k0:4')); Z=s.Matrix(s.symbols('z0:3')); x=(k.T*k)[0]; f=s.symbols('f'); A=sum((s.I*T.T*k*z*f for T,z in zip(eta,Z)),s.zeros(4,1));
assert s.simplify((k.T*A)[0])==0
J=s.Matrix([s.simplify(s.I*(k.T*T*A)[0]) for T in eta]); assert s.simplify(J+x*f*Z)==s.zeros(3,1)
assert s.simplify(J.subs(f,1/x)+Z)==s.zeros(3,1)
p,L,q=s.symbols('p L q', positive=True)
U=s.Rational(1,2)*(L**6/3-q*L**4/2+q**2*L**2-q**3*s.log((L**2+q)/q))
assert s.simplify(s.diff(U,L)-L**7/(L**2+q))==0
assert s.limit(U,q,0,dir='+')==L**6/6
assert s.limit(q*U,q,0,dir='+')==0
# Saturated source derivative: V degree4, V^3=0, coefficient V².
V,b,h,sigma=s.symbols('V beta h sigma'); D0sq=1+2*b*b*V/h**2+3*b**4*V**2/h**4
term=2*sigma*b*V/h*D0sq
assert s.simplify(s.expand(term).coeff(V,2)*h**4)==4*sigma*b**3*h
assert (-8+6+2+8)+(-8+8+4)+(-8+4+4)==12
print('physical source map checks passed')
