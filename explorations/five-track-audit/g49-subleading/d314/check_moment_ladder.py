"""Finite differences of Gamma averages for monomial and Laplace probes."""
import sympy as s
n,k=s.symbols('n k', integer=True, nonnegative=True)
x,z=s.symbols('x z',positive=True)
for n in range(6):
    for m in range(1,6):
        for p in range(8):
            a=sum((-1)**(m-j)*s.binomial(m,j)*s.gamma(n+j+p+2)/s.gamma(n+j+2) for j in range(m+1))
            b=0 if p<m else s.factorial(p)/s.factorial(p-m)*s.gamma(n+p+2)/s.gamma(n+m+2)
            assert a==b
        a=sum((-1)**(m-j)*s.binomial(m,j)*(1+z)**(-n-j-2) for j in range(m+1))
        b=(-z)**m*(1+z)**(-n-m-2)
        assert s.factor(a-b)==0
print('Gamma finite-difference and signed Laplace diagnostics passed (30 moment/difference pairs).')
