from fractions import Fraction as F
from math import factorial, pi, sqrt
from cmath import exp
# A,B,C,D; exact basis maps b0:
def basis(j): return tuple(F(int(i==j)) for i in range(4))
z=(F(0),)*4
A,B,CC,D=map(basis,range(4))
def lin(M,v): return tuple(sum(M[j][i]*v[j] for j in range(4)) for i in range(4))
b0=(z,A,z,CC)
# −1/4 times two gamma+gamma− permutations with [gamma+,beta−]=1
Q=(z,tuple(-F(1,2)*x for x in CC),z,z)
P=((0,0,0,1),(0,0,-1,0),(0,-1,0,0),(1,0,0,0))
def pair(v,w): return sum(v[i]*P[i][j]*w[j] for i in range(4) for j in range(4))
for i,v in enumerate((A,B,CC,D)):
    assert lin(Q,lin(Q,v))==lin(b0,lin(b0,v))==z
    assert tuple(a+b for a,b in zip(lin(Q,lin(b0,v)),lin(b0,lin(Q,v))))==z
    for w in (A,B,CC,D):
        assert pair(lin(Q,v),w)+(-1)**i*pair(v,lin(Q,w))==0
assert pair(A,D)==pair(D,A)==1
assert pair(B,CC)==pair(CC,B)==-1
# real i phi B under exp(S), coefficient -1/2 <B,QB>
assert -F(1,2)*pair(B,lin(Q,B))==-F(1,4)
for m in range(21):
    for k in range(m//2+1):
        assert 4*(m-k)-2*(m-2*k)==2*m
assert F(1,4)**2==F(1,16)
C=2.3; R=18; n=24000; step=2*R/n
maxerr=0.; rows=0
for J in (0j,.7+0j,.7+.4j,.8j,-.6-.5j):
    ZZ=exp(-J*J/C)
    for m in range(9):
        Pm=sum(factorial(m)/(factorial(m-2*k)*factorial(k)*2**k)*(2*J/C)**(m-2*k)*(-2/C)**k for k in range(m//2+1))
        exact=ZZ*Pm
        ss=0j
        for i in range(n+1):
            s=-R+i*step
            v=(1j*s)**m*exp(-C*s*s/4-1j*J*s)
            ss+=v*(1 if i in (0,n) else 4 if i%2 else 2)
        got=ss*step/(3*sqrt(4*pi/C))
        er=abs(got-exact)/max(1.,abs(exact)); maxerr=max(maxerr,er); rows+=1
        assert er<2e-11
print(f'quartet, scaling, {rows} complex Gaussian contour moments pass: {maxerr:.3g}')
