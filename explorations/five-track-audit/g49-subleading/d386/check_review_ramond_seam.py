"""Independent exact rational/determinant/BPZ tests of D386 ordinary R tower."""
import sympy as s
from math import factorial
# separated exact rational positions
u,v,f,d,a=map(s.Rational,[0,1,2,4,3])
for n in range(0,9):
    if n==0:
        T=lambda a:1/(u-a)
    else:
        M=s.Matrix(n,n,lambda j,k:(-1)**j*factorial(j+k+1)/(f-d)**(j+k+2))
        det_expected=(-1)**(n*(n-1)//2)*s.prod(factorial(j)*factorial(j+1) for j in range(n))/(f-d)**(n*(n+1))
        assert M.det()==det_expected
        row=s.Matrix(1,n,lambda j,k:factorial(k+1)/(u-d)**(k+2))
        def T(a):
            col=s.Matrix(n,1,lambda j,k:(-1)**j*factorial(j)/(f-a)**(j+1))
            return 1/(u-a)-(row*M.inv()*col)[0]
    assert T(d)==(u-f)**n/(u-d)**(n+1)
    for a1 in [v,a,s.Rational(5,2)]:
        assert T(a1)-T(d)==(f-u)**n*(a1-d)**(n+1)/((u-d)**(n+1)*(u-a1)*(f-a1)**n)
    X=(v-f)*(u-d)/((u-f)*(v-d))
    assert (T(d)-T(v))*X**n==1/(u-d)-1/(u-v)
# ordered c triple derivatives and raw b0 only triple.
f,d,v,z=s.symbols('f d v z')
V=lambda x,y,z:(x-y)*(x-z)*(y-z)
N1=s.diff(V(f,d,z),z).subs(z,d)
N2=s.diff(V(f,z,d),z).subs(z,f)
assert s.simplify(N1+(f-d)**2)==0 and s.simplify(N1-N2)==0
assert s.simplify(V(v,f,d)/N1+(v-f)*(v-d)/(f-d))==0
# adjacent level coefficient after BPZ oddness
N,eps,D=s.symbols('N eps D',nonzero=True)
assert s.simplify(D/(-eps*D*N)+eps/N).subs(eps,1)==0
assert s.simplify(D/(-eps*D*N)+eps/N).subs(eps,-1)==0
# relative h/h tensor sign from the corrected top and ordered antisymmetry.
h=s.symbols('h',positive=True)
assert s.simplify((1/s.sqrt(2))*(-s.I/s.sqrt(2))*(-s.I/h)*(-2*h))==1
L,dh,dL=s.symbols('L dh dL',real=True)
short=1-s.exp(-L*h);long=s.exp(-L*h)
d=lambda F:s.diff(F,h)*dh+s.diff(F,L)*dL
assert s.simplify(d(short)+d(long))==0
# current collar residue orientation
res=s.symbols('r',real=True)
theta=s.symbols('theta',real=True)
assert s.integrate(2*s.I*res,(theta,s.pi,0))/(2*s.pi*s.I)==-res
assert s.integrate(2*s.I*res,(theta,0,s.pi))/(2*s.pi*s.I)==res
print("Independent all-n determinant/endpoints, BPZ and raw b0 ratio, corrected contact sign and collar orientation PASS")
