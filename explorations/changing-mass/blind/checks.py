import numpy as np
from mpmath import mp,quad,besselj,besselk,sqrt,inf,quadosc,pi,mpf
for a,c in ((1,.3),(1,.06),(2,1)):
    f=lambda t:besselj(0,a*t)**2*besselk(0,c*t)*t
    print("int J0^2 K0 t:",quad(f,np.arange(0,40/c,2.0).tolist()),"closed form",1/(c*sqrt(c*c+4*a*a)))
# D=4: G_m inside the cone as a series in tau^2, volume V = pi tau^4/24: odd powers of tau^2 are present => not analytic in V
m=1
print("D=4 G(tau) at small tau:",-besselj(1,mpf('1e-3'))/(4*pi*mpf('1e-3')),"= -m^2/8pi =",-1/(8*pi))
# D=2 uniqueness of L_N: E[L_N(s)] = J0(sqrt(2 mu V))
from scipy.special import eval_laguerre,j0
from scipy.stats import poisson
for rho,mu,V in((1,1,20),(2,3,10)):
    n=np.arange(0,400);print(np.sum(poisson.pmf(n,rho*V)*eval_laguerre(n,mu/2/rho)),j0(np.sqrt(2*mu*V)))
# recursion coupling: Ubar(V) = -(mu/(mu+2rho)) (1-J0(sqrt(2rho+mu) tau)); check G = 1/2 + Ubar/2 + rho Ubar*G via transform
mu,rho,k=1.,2.,.7; Uh=-(2*mu/(mu+2*rho))*(1/k**2-1/(k**2+mu+2*rho)); print(1/(k*k+mu), 1/k**2+Uh/2+rho*Uh/(k*k+mu))
x=np.linspace(.5,2.5,2001);y=x/(2+np.sqrt(np.exp(x*x)-1));print("best constant in accuracy bound",y.max())
