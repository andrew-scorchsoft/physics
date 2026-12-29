"""Own 2D de Sitter simulation. Sprinkle between two comoving events, count, average.
Rule A (count only): (1/2)L_N(m^2/2rho).  Rule B (stepped, control): (1/2)(1+(m^2/2rho)C)^-1 on the SAME webs,
whose exact average solves the curved wave equation. Exact answer: (1/2)P_nu(cosh H tau)."""
import numpy as np, mpmath as mp
from scipy.linalg import solve_triangular
from scipy.special import j0
rng=np.random.default_rng(61); m=1.
def lag(n,x):
    a,b=1.,1.-x
    if n==0:return a
    for k in range(1,n): a,b=b,((2*k+1-x)*b-k*a)/(k+1)
    return b
def run(H,tau,rho,S,stepped=True):
    E=(1-np.exp(-H*tau))/H; a=lambda e:1/(1-H*e); amax=a(E)
    A=[];B=[];n=[]
    for _ in range(S):
        M=rng.poisson(rho*amax**2*E*E/2)                 # box in light-cone coords, du dv/2 = d eta dx
        u=rng.uniform(0,E,M); v=rng.uniform(0,E,M); keep=rng.random(M)<(a((u+v)/2)/amax)**2
        u,v=u[keep],v[keep]; o=np.argsort(u+v); u,v=u[o],v[o]; N=len(u); n.append(N)
        mu=m*m/(2*rho); A.append(lag(N,mu)/2)
        if stepped:                                      # all points lie between the ends
            C=((u[None,:]<u[:,None])&(v[None,:]<v[:,None])).astype(float)  # C[i,j]: j before i
            y=solve_triangular(np.eye(N)+mu*C,np.ones(N),lower=True,unit_diagonal=True)
            B.append(.5*(1-mu*y.sum()))
    f=lambda x:(np.mean(x),np.std(x)/np.sqrt(len(x)))
    return np.mean(n),f(A),f(B) if stepped else None
nu=lambda H:mp.mpc(-.5,mp.sqrt(m*m/H/H-.25))
for H,tau in((.25,6.),(.25,9.)):
    exact=float(mp.re(mp.legenp(nu(H),0,mp.cosh(H*tau),type=3)))/2
    V=4/H**2*np.log(np.cosh(H*tau/2)); pred=j0(m*np.sqrt(2*V))/2
    print(f'H={H} tau={tau}: true wave {exact:+.4f}; predicted count-rule average, every density {pred:+.4f}; tau_V={np.sqrt(2*V):.3f}; flat J0(m tau)/2 {j0(m*tau)/2:+.4f}')
    for rho,S in((1,6000),(4,3000),(16,500)) if tau<8 else((1,6000),(4,2000),(16,200)):
        n,A,B=run(H,tau,rho,S)
        print(f'   rho={rho:3d}  mean N {n:7.1f} (rho V {rho*V:7.1f})   count rule {A[0]:+.4f}+-{A[1]:.4f}   stepped rule {B[0]:+.4f}+-{B[1]:.4f}')
    n,A,_=run(H,tau,100,300,False)
    print(f'   rho=100  mean N {n:7.1f} (rho V {100*V:7.1f})   count rule {A[0]:+.4f}+-{A[1]:.4f}')
print()
print('A count-only rule with H built in CAN be right in de Sitter: true wave is an entire function of V,')
print('so weights f(n)=sum_j binom(n,j) j! c_j/rho^j have it as exact average. Check at H=0.25, rho=1:')
mp.mp.dps=60; H=mp.mpf(1)/4; NU=mp.mpc(-.5,mp.sqrt(m*m/H/H-.25))
g=lambda V:mp.hyp2f1(-NU,NU+1,1,1-mp.exp(H*H*V/2))/2
J=150; R=mp.mpf(60); K=512
vals=[g(R*mp.expjpi(2*mp.mpf(k)/K)) for k in range(K)]
c=[mp.re(sum(vals[k]*mp.expjpi(-2*mp.mpf(k*j)/K) for k in range(K))/K/R**j) for j in range(J)]
f=[sum(mp.binomial(n,j)*mp.factorial(j)*c[j] for j in range(min(n,J-1)+1)) for n in range(140)]
for tau in(3,6,9):
    V=4/H**2*mp.log(mp.cosh(H*tau/2)); av=sum(mp.exp(-V)*V**n/mp.factorial(n)*f[n] for n in range(140))
    print(f'   tau={tau}: Poisson average {float(av):+.6f}, true wave {float(mp.re(mp.legenp(NU,0,mp.cosh(H*tau),type=3)))/2:+.6f}')
print('   largest |f(n)|, n<140:',float(max(abs(x) for x in f)))
