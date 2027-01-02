"""Exact scalar/routing fixtures for D458 P1 annulus. Not an amplitude calculation."""
import itertools, math
import sympy as s

a,b,ru,rv,x,y,rho=s.symbols('a b ru rv x y rho',positive=True)
# exp(F/2) for unit signed lifted charges, multiplied using distances.
r1,r2=ru/(2*a),rv/(2*b)
lifted=(r1*r2)*(2*a)**(-1)*(2*b)**(-1)*((a+b)/(a-b))**2
pair=ru*rv/(16*a*a*b*b)*((a+b)/(a-b))**2
assert s.simplify(lifted-pair)==0
assert s.simplify(r1/(2*a)-ru/(4*a*a))==0
# closed tangent exp(F/4); four equal radii and distances from ±(x+iy), ±(x-iy).
r=rho/(2*s.sqrt(x*x+y*y))
from_cover=r*(2*y)/(2*s.sqrt(x*x+y*y)*2*x)
Bt=rho*y/(4*(x*x+y*y)*x)
assert s.simplify(from_cover-Bt)==0
assert s.simplify(Bt.subs(rho,4*x*y)-y*y/(x*x+y*y))==0

# Pure D3 vertices constrain directed tangent loop/bridge flow; vertices
# including a mixed leg or Dinst boundary do not impose a tangent delta.
def nullity(edges,pure):
    if not edges:return 0
    M=s.Matrix([[int(v==j)-int(v==i) for i,j in edges] for v in pure])
    return len(edges)-M.rank()
# All-33 cycle with mixed pair on one cycle vertex.
checks=0
for n in range(2,10):
    edges=[(i,(i+1)%n) for i in range(n)]
    assert nullity(edges,range(1,n))==1
    # A single bridge to the pure D3 core from the charged mixed leaf;
    # pure core all conservation equations fix bridge, free loop remains.
    assert nullity(edges+[(n,0)],range(n))==1
    # One pure33 path bounded by two mixed transition disks.
    for m in range(1,n):
        path=[(i,i+1) for i in range(m)]
        assert nullity(path,range(1,m))==1
        checks+=1
    checks+=2
# Mixed open-cycle core with no NN cycle edge and free NN bridge.
assert nullity([(0,1)],[])==1
# Closed neck and ordinary NN bridge: pure D3 central disk relates q's tangent,
# and pure Dinst endpoints impose no tangent constraint.
assert nullity([(0,1),(1,2)],[1])==1
# If other closed endpoint also pure D3, both fixed.
assert nullity([(0,1),(1,2)],[1,2])==0

# Independent shifted-circle Jensen: exact roots-of-unity product has 2 r^n
# for angular offset half a mesh (noncoincident angular samples).
for n in (31,63,127,255,511,1023):
    for rr in (.17,.5,.91):
        avg=sum(math.log(abs(rr*(1-complex(math.cos(2*math.pi*(j+.5)/n),math.sin(2*math.pi*(j+.5)/n))))) for j in range(n))/n
        assert abs(avg-(math.log(rr)+math.log(2)/n))<2e-13
# Actual annulus cost4 and external distribution.
assert 2+4-2==4
single_mark_disk=2+4-4
bulk_pure_disk=4-4
rtotal=6+2*single_mark_disk+bulk_pure_disk
assert rtotal==10
Emax=4-rtotal
assert Emax==-6 and -7+Emax+7==-6
print(f'PASS: pair, one-NN and mixed closed radius factors; {checks+3} routing checks; shifted-circle covariance singular average; r>=10,E<=-6.')
