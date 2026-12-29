"""Four short checks. n = D-2 is the dimension of the edge."""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import gamma
n,R,k,T0,T,Rs=sp.symbols('n R kappa T0 T R_s',positive=True)
# A. the multiplier: V_{D-1}-rule minus V_D-rule, and the trace coefficient, for symbolic n
c=n*(n+1)/(2*R**2); assert sp.simplify((n/R)*(4*(n+1)/(8*R))-c)==0            # 8R dV_{D-1}=4(D-1)dV_D without trace
G=k/(8*sp.pi); tr=(n/R)/(8*R)*(2*k/n)/(4*G); assert sp.simplify(tr-sp.pi/(2*R**2))==0; print('A. trace coefficient is pi/2R^2 in every D')
# B. uniform source against Erices (Zenodo 25606173) eq. 4, with N = D-1 = their n
N=n+1; intb=R**(N+1)/(N*(N+2)); intF=4*R**(N+3)/(N*(N+2)*(N+3))
ours=-4*G*(2*sp.pi*T0*intb-sp.pi/(2*R**2)*T*intF)/R**n
eri=(-k*T0*R**2/(N*(N+2))-(N-1)*Rs*R**2/(2*N*(N+2)*(N+3))).subs(Rs,-2*k*T/(N-1))
assert sp.simplify(ours-eri)==0; print('B. uniform source reproduces Erices eq. 4, trace term included, for every D')
# C. paper, Limits: K-Q = Omega n(n+2)/(128 G R^2) int phi^2 for tensor waves, D>4. Is that just a minimal scalar's trace?
# minimal scalar: trace = -(n/2)(d chi)^2 = -(n/4) box chi^2 on shell; box F = -2(n+2)+4R delta(t); K_vac = int beta T00 + (pi n/2R) int chi^2 (Longo-Morsella)
bulk=-(sp.pi/(2*R**2))*(-n/4)*(-2*(n+2)); sl=-(sp.pi/(2*R**2))*(-n/4)*4*R
assert sp.simplify(sl-sp.pi*n/(2*R))==0                                      # the slice part turns K_min into K_vac
g=sp.symbols('G'); assert sp.simplify(bulk/(32*sp.pi*g)+n*(n+2)/(128*g*R**2))==0
print('C. Q-K for tensor waves = trace term of an ordinary massless scalar, exactly; for n=2 it is -2 pi/R^2')
# D. exact, not linearised: closed radiation universe at its turning point, compared with the flat ball of the SAME V_D
def ratio(n,kk,R=1.0):
    # conformal time, a(0)=1, a'(0)=0, kappa*rho = n(n+1)k/2
    s=solve_ivp(lambda t,y:[y[1],kk*((2-n)*y[0]**(1-n)-2*y[0])/2,y[0]**(n+2)],[0,R*1.05],[1,0,0],rtol=1e-13,atol=1e-15,dense_output=True)
    q=np.sqrt(kk); S=lambda x:np.sin(q*x)/q
    V=2*quad(lambda x:S(x)**n*s.sol(R-x)[2],0,R,epsabs=1e-14,epsrel=1e-13)[0]
    r0=(V*(n+1)*(n+2)/2)**(1/(n+2)); A=S(R)**n
    return -(A-r0**n)/(n*(n+1)*kk/2*S(R)**(n+2)/((n+1)*(n+3)))               # should tend to 1
for m in (1,2,3,4):
    a,b=ratio(m,2e-2),ratio(m,1e-2); print(f'D. D={m+2}: exact ratio {a:.6f}, {b:.6f} at falling density; extrapolates to {2*b-a:.6f}')
