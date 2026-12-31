"""D368: direct real SWY measure, Borel kernel, and all-orders flat countermodel."""
import mpmath as mp
import sympy as sp
import numpy as np
from scipy.special import roots_laguerre, gamma
from scipy.integrate import quad

r,H = sp.symbols("r H", real=True)
# Remove the common exponential analytically, not by a numerical cancellation.
q = r**9
for _ in range(4):
    q = sp.diff(q,r)-(4*r+H)*q
P = sp.cancel(q/r**5).expand()
assert P.is_polynomial(r,H)
assert sp.expand(P.subs({r:-r,H:-H},simultaneous=True)-P)==0
assert min(i for (i,j),v in sp.Poly(P,r,H).terms())>=0
print("Polynomial coefficients:", len(sp.Poly(P,r,H).terms()),
      "; simultaneous r,H parity even")
# With r=t*r0/kappa,H=kappa*h/t, t H^3 P is a finite Laurent
# polynomial in t^2=g, times the exact Gaussians.
for (i,j),v in sp.Poly(P,r,H).terms():
    assert (1+i-j-3)%2==0
print("All microscopic prefactor powers are integer g powers")

# Borel transform coefficients for m=0 through seven derivatives:
# (-d_h)^m (h²+4cs)^(-1/2) = sum_j (-c)^j Gamma(m+2j+1)/(j!)²/h^(m+2j+1) s^j.
h,c,s = sp.symbols("h c s", positive=True)
for m in range(8):
    b0=(-1)**m*sp.diff((h*h+4*c*s)**(-sp.Rational(1,2)),h,m)
    for j in range(6):
        lhs=sp.diff(b0,s,j).subs(s,0)/sp.factorial(j)
        rhs=(-c)**j*sp.factorial(m+2*j)/sp.factorial(j)**2/h**(m+2*j+1)
        assert sp.simplify(lhs-rhs)==0
print("48 exact Borel coefficients agree")
mp.mp.dps=28
for m in (0,2,5,9):
    hh=mp.mpf("0.37"); cc=mp.mpf("0.23")
    expr=(-1)**m*sp.diff((h*h+4*c*s)**(-sp.Rational(1,2)),h,m)
    borel=sp.lambdify((h,c,s),expr,"mpmath")
    for gg in (mp.mpf(".01"),mp.mpf(".4")):
        lhs=mp.quad(lambda rr: rr**m*mp.exp(-hh*rr-cc*gg*rr**2),[0,mp.inf])
        rhs=mp.quad(lambda u: mp.exp(-u)*borel(hh,cc,gg*u),[0,mp.inf])
        assert abs(lhs-rhs)/lhs < mp.mpf("1e-17")
print("Eight direct-vs-Borel Laplace integrals agree")

# Pointwise-in-H vanishing protected rows, tested numerically as a
# derivative integration, and fourth nonzero moment as a positive integral.
pn=sp.lambdify((r,H),P,"numpy")
for HH in (0.15,0.7,1.3,3.0):
    for n in (0,1,2):
        direct=quad(lambda rr: rr**(5+2*n)*np.exp(-2*rr*rr-HH*rr)*pn(rr,HH),
                    0,np.inf,epsabs=1e-9,epsrel=1e-10)[0]
        expected=0 if n<2 else 24*quad(lambda rr: rr**9*np.exp(-2*rr*rr-HH*rr),
                                  0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
        assert abs(direct-expected)<2e-9*(1+abs(expected)),(HH,n,direct,expected)
print("12 separated radial moment checks agree")

# Integrated n=2 result divided by its actual leading normalisation.
# H^2 from transverse measure and H^3 from defect give H^5.
def pos_integral(r0):
    v=quad(lambda H0: H0**5*np.exp(-H0*H0-r0*H0),
           0,np.inf,epsabs=1e-12,epsrel=1e-11)[0]
    return r0**9*np.exp(-2*r0*r0)*v
A=24*quad(pos_integral,0,np.inf,epsabs=1e-12,epsrel=1e-10)[0]/gamma(3.5)
# Independent Gauss-Laguerre quadrature in x=2r²,y=H², including Jacobians
# r^9 dr=x^4 dx/64; H^5 dH=y² dy/2.
x,w=roots_laguerre(160)
B=(24/128)*np.sum(w[:,None]*w[None,:]*x[:,None]**4*x[None,:]**2
                  *np.exp(-np.sqrt(x[:,None]*x[None,:]/2)))/gamma(3.5)
assert A>0 and abs(A-B)/A<2e-5,(A,B)
print("Relative n=2 coefficient for bounded defect:",A,
      "independent quadrature:",B)
