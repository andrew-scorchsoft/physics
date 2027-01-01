from collections import defaultdict
import math
N=10
def mul(A,B):
    C=defaultdict(int)
    for a,x in A.items():
        for b,y in B.items():
            if a&b: continue
            s=(-1)**sum((a>>i)&1 and (b>>j)&1 for i in range(N) for j in range(i))
            C[a|b]+=s*x*y
    return {k:v for k,v in C.items() if v}
e=lambda i:{1<<i:1}
Xi={0:1}
for j in range(5):Xi=mul(Xi,{1<<j:1,1<<(j+5):1})
F=[{m:c for m,c in mul(e(i),Xi).items() if (m&31).bit_count()==3 and (m>>5).bit_count()==3} for i in range(5)]
assert len(Xi)==32 and all(len(f)==6 for f in F)
for a in range(2):
    for i in range(5):
        for j in range(i,5):
            C=defaultdict(int,mul(e(5*a+i),F[j]))
            if i!=j:
                for k,v in mul(e(5*a+j),F[i]).items(): C[k]+=v
            assert not any(C.values())
print('PASS 30 exact wedge annihilator tests; F_i linear, not divisible by product')
def integrate(f,n=20000):
    step=1/n
    return step/3*(f(0)+f(1)+sum((4 if i%2 else 2)*f(step*i) for i in range(1,n)))
for alpha in [2.5,4]:
    t0=1/(4*alpha**2);h=1e-6
    for c in [0,.25,.5]:
        def integrand(s):
            if s==0:return 0.
            q=s**4;t=t0*q;b=(1-t)/(1+t)
            return 4*s**(4*h-1)*alpha**(-4*h)*(math.expm1(-2*h*math.log1p(t))*(1/b-c)+1/b-1)
        val=integrate(integrand);target=-2*math.log1p(-t0)
        assert abs(val-target)<1e-6
        print('R collar',alpha,c,val,target)
# Independent CP left and right test on complexified matrix algebra.
from sympy import Matrix, zeros, symbols, expand
def E(i,j):
    m=zeros(3);m[i-1,j-1]=1;return m
f0,g,f1,r1,s1=symbols('f0 g f1 r1 s1')
r=f0+g*r1;s=-f0+g*s1;f=f0+g*f1
act=lambda C,X:r*C*X+s*X*C
C,D,X=E(1,2),E(2,3),E(3,1)
M=(act(C,act(D,X))-act(D,act(C,X))-f*act(C*D-D*C,X)).applyfunc(lambda x:expand(x).coeff(g,1))
assert (M-Matrix.diag(f0*(r1-f1),0,f0*(s1+f1))).applyfunc(expand)==zeros(3)
print('PASS independent first-order CP representation fixture')

