"""Compact boundary, threshold bound and a charged missing-contact control."""
import sympy as s
import mpmath as mp

a,b,c,d,h,M,N,Z=s.symbols('a b c d h M N Z', positive=True)
R=a+b+h+c*d/(c+d)
U=s.Matrix([[a+b+h+d,d],[d,c+d]])
assert s.factor(U.det()-(c+d)*R)==0
# M and N are squared compact momenta of r and q. Z=2r_KK.q_KK.
G=U.det()**(-2)*s.exp(-(a+b+h)*M-c*N-d*(M+N+Z))
assert s.simplify(G.diff(h,2)-G.diff(a,b))==0
assert s.simplify(G.subs({a:0,b:0,h:0})-s.exp(-c*N-d*(M+N+Z))/(c*d)**2)==0
assert s.factor(U.inv()[0,0]-1/R)==0
g=c*d/(c+d)
assert s.simplify(s.integrate(a/((a+g)**4*(c+d)**2),(a,0,s.oo))-1/(6*c**2*d**2))==0

mp.mp.dps=36
pi=mp.pi
# Integrate u=alpha+beta, including the zero mode.
for c,d,M in [(1,2,0),(3,5,2),(mp.mpf('0.008'),4,15)]:
    g=mp.mpf(c)*d/(c+d)
    def kernel(u):
        r=u+g
        return u*mp.exp(-u*M)*(6/r**4+4*M/r**3+M**2/r**2)/(c+d)**2
    assert abs(mp.quad(kernel,[0,g,1+g,mp.inf])*(c*d)**2-1)<mp.mpf('1.e-28')

# Direct x Fourier projection after summing the m-row analytically:
# sum_m 1/((m+b)^2+a^2)^2 = -(1/(2a)) d_a [pi sinh(2pi a)/(a(cosh(2pi a)-cos(2pi b)))].
def row(a,b):
    u,v=mp.cosh(2*pi*a),mp.cos(2*pi*b)
    return pi*mp.sinh(2*pi*a)/(2*a**3*(u-v))+pi**2*(u*v-1)/(a**2*(u-v)**2)

def eps(k,y):
    if not k: return 2*mp.zeta(4)*y**2+pi*mp.zeta(3)/y
    return 2*pi**2*k*sum(mp.mpf(1)/j**3 for j in range(1,k+1) if k%j==0)*mp.exp(-2*pi*k*y)*(1+1/(2*pi*k*y))

for y in (mp.mpf('0.8'),mp.mpf('1.3')):
    def direct(x):
        # Include the exact constant of the omitted n>18 rows.
        return eps(0,y)+2*y*y*sum(row(n*y,n*x)-pi/(2*(n*y)**3) for n in range(1,19))
    points=64
    projection=sum(direct(mp.mpf(k)/points)**2*mp.cos(2*pi*k/points) for k in range(points))/points
    convolution=2*sum(eps(n,y)*eps(n+1,y) for n in range(20))
    assert abs(projection-convolution)<mp.mpf('1.e-28') and projection>0
    print('y',y,'charge one J_f^2 at area 1',mp.nstr(projection/(16*pi**6),18))
print('Boundary, zero-mode, threshold majorant, Fourier and nonzero control passed')

# Outer angular calculation. First test the Laplace transform of the
# sphere integral independently, then the remaining parameter integral.
for t in (mp.mpf('0.02'),mp.mpf('0.9'),mp.mpf('4')):
    val=mp.quad(lambda a:mp.exp(-a)*mp.hyp0f1(2,-a*t), [0,1,mp.inf])
    assert abs(val+mp.expm1(-t)/t)<mp.mpf('1.e-26')
    val=mp.quad(lambda b:-mp.exp(-b)*mp.expm1(-b*t)/(b*t), [0,1,mp.inf])
    assert abs(val-mp.log1p(t)/t)<mp.mpf('1.e-26')
print("Nonzero-transfer sphere moments and Laplace integrals passed")
