"""Numbers used by the no-go in 2D and by the 4D statements. mu0 = mean mass squared, A = half-range, lam = A^2/rho.
In light-cone coordinates with d2z = du dv."""
import numpy as np
from scipy.special import j0,i0,j1,k0
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
print("1. exact series for W against the closed form c I0(kappa tau)/(4 sqrt(4mu0^2+c^2)), c=lam/2")
# W depends on tau only: W=g+lam g*W. Solve along rays: W(u,v)=g(uv)+lam int g((u-u')(v-v'))W(u'v')du'dv'
# power series in X=uv: g=sum g_k X^k, convolution of X^a and X^b = a!^2 b!^2/((a+b+1)!)^2 X^(a+b+1)
from mpmath import mp,mpf,factorial,binomial,besseli,sqrt as ms,besselj
mp.dps=80
def W(tau,mu0,lam,K=260):
    X=mpf(tau)**2/2; mu0=mpf(mu0); lam=mpf(lam)
    # J0(sqrt(2 mu0 X))^2 = sum_k (-1)^k C(2k,k)/(k!)^2 (mu0 X/2)^k
    G=[(-mu0/2)**k*binomial(2*k,k)/4 for k in range(K)]   # g_k k!^2
    w=[mpf(0)]*K                                          # w_k k!^2
    for n in range(K):
        w[n]=G[n]+lam*sum(G[a]*w[n-1-a] for a in range(n))
    return sum(w[k]*X**k/factorial(k)**2 for k in range(K))
for mu0,lam in ((1,1),(1,.25)):
    c=lam/2; kap=np.sqrt(2*mu0*(np.sqrt(1+c*c/(4*mu0**2))-1))
    assert abs(kap*np.sqrt(kap**2+4*mu0)-c)<1e-12
    for t in (10,20,30):
        print(f"  mu0={mu0} lam={lam} tau={t}: series {float(W(t,mu0,lam)):.5f}  closed form {c*i0(kap*t)/(4*np.sqrt(4*mu0**2+c*c)):.5f}  kappa={kap:.4f}")
print("2. transform: int_0^inf J0(m t)^2 K0(p t) t dt = 1/(p sqrt(p^2+4m^2))")
for p in (.7,2.): print("  ",p, quad(lambda t:j0(t)**2*k0(p*t)*t,0,60,limit=500)[0], 1/(p*np.sqrt(p*p+4)))
print("3. x/(e^x-1) at 1, 10, 100:",[f"{x/np.expm1(x):.3g}" for x in (1,10,100)])
r=minimize_scalar(lambda x:-x/(2+np.sqrt(np.expm1(x*x))),bounds=(.1,2),method='bounded'); print("4. accuracy constant",-r.fun)
print("5. 4D gradient floor, coefficient of g/(tau sqrt rho): quoted 1/(24 sqrt3 pi^2) =",1/(24*np.sqrt(3)*np.pi**2),
      " with exp(-p) instead of 1-p:",np.exp(-.5)/np.sqrt(2)/(16*np.pi**2))
print("6. small-tau slope in mu of the 4D massive wave -sqrt(mu)J1(sqrt(mu)t)/(4 pi t): ",
      (-np.sqrt(1.1)*j1(np.sqrt(1.1)*1e-3)+j1(1e-3))/(4*np.pi*1e-3)/.1," against -1/(8pi) =",-1/(8*np.pi))
