"""Exact matrix for finite prime tests of the compact-band axis source."""
import sympy as s
for J in range(1,6):
    primes=list(s.primerange(2,100))[:J]
    ks=[1]+primes
    def S(k,j):
        return sum((s.Rational(d*d,k))**j for d in s.divisors(k))
    A=s.Matrix([[S(k,j) for j in range(J+1)] for k in ks])
    x=[s.Integer(2)]+[p+s.Rational(1,p) for p in primes]
    V=s.prod(x[j]-x[i] for i in range(J+1) for j in range(i+1,J+1))
    assert A.det()==V!=0
    if J==2:
        print("charges 1,2,3:",A,"det=",V)
        moments=s.Matrix([-1,1,0])
        assert (A*moments)[0]==0 and (A*moments)[1]==s.Rational(1,2)
print("finite exact all-charge Laurent test and charge-one counterexample: pass")
