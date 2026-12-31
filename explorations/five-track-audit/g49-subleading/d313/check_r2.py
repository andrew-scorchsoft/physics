"""R2.md algebra checks. No worldsheet or IR assertion is tested."""
from sympy import symbols, exp, pi, sqrt, integrate, Rational as R, oo, gamma, simplify, diff

g, h, x, c, y = symbols('g h x c y', positive=True)
a = g/(16*pi**3)
assert integrate(4*pi**2*x*exp(-h*x), (x,0,oo)) == (2*pi)**2/h**2
v = integrate(4*pi**2*x*x**4*(pi/x)**3*exp(-a*x**2), (x,0,oo))
assert simplify(v*g**R(7,2)/(4*pi**14) - 16*g**2/pi**4) == 0
u = exp(-c*y)/sqrt(y)
assert simplify((diff(u,y,2)-c**2*u)*y**2/u - c*y - R(3,4)) == 0
for n in (0,1,2):
    z = lambda k: integrate(x**(2*n+2+k)*exp(-x*x), (x,0,oo))
    m = gamma(n+2)/gamma(n+R(3,2))
    assert simplify(z(1)/z(0)-m)==0
    assert simplify(z(-1)/z(0)-m/(n+1))==0

# The average over independent transverse reversals removes
# every pattern with at least one lower spinor selected.
for mask in range(256):
    assert sum((-1)**((s&mask).bit_count()) for s in range(256)) == 256*(mask==0)

def parts(n, cap=8):
    if not n:
        yield ()
    for d in range(1,min(cap,n)+1):
        for rest in parts(n-d,d):
            yield (d,)+rest

# A spare pair of θ costs at least four eighths after excluding θ²w².
bound={}
for block in parts(8):
    odd=sum(d%2 for d in block)
    cost=sum(-8+5*d+3*(d%2) for d in block)
    bound[block]=cost+4*((8-odd)//2)
assert [p for p,b in bound.items() if b<=4]==[(1,)*8]
assert min(b for b in bound.values() if b)==6
print("SWY measure, Fourier derivative, three radial ratios,")
print("256 sign patterns and", len(bound), "source partitions verified.")
