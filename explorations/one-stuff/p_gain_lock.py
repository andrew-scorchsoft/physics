"""D263 role P. The locked medium: drag gain paired with a sideways-stress loss. Run: python3 p_gain_lock.py"""
import numpy as np, sympy as sp
from scipy.optimize import minimize
A,k,w,u,J,eps=sp.symbols('A k w u J epsilon',positive=True)
D=(w**2/u**2-k**2)
S=w*J/k                                            # conservation: k * T_kT = w * T_0T
print("1. drag alone      :",sp.factor(A*J**2/D*1),"  (= -A J^2/k^2 * 1/(1-w^2/u^2k^2))")
tot=sp.simplify((A*J**2-(1-eps)*A*S**2/u**2)/D)
print("   with stress lock:",sp.factor(tot.subs(eps,0)),"  for every u: Einstein's instantaneous drag")
print("   lock off by eps :",sp.simplify(tot+A*J**2/k**2))
print("2. Quantum noise. On the gain line Im chi ~ diag(-1,+1) in (drag, stress); matter sees only (1,1).")
print("   N=S(-w) and N+diag(-1,1) must both be non-negative. Least noise seen by matter against noise P in the drag channel:")
for P in (0,1,10,1e3,5e5):
    p,r=P+1,P+1                                     # N=[[P+1,-q],[-q,r]], minimise over r and q
    f=lambda t:(P+1)+t-2*np.sqrt(max(min((P+1)*t,P*(t+1)),0))
    ts=np.concatenate([np.linspace(0,3*P+3,4001),[P]]); best=min(f(t) for t in ts)
    print("      P=%-8g least %.3e   formula (sqrt(P+1)-sqrt(P))^2 = %.3e"%(P,best,(np.sqrt(P+1)-np.sqrt(P))**2))
rng=np.random.default_rng(1); bad=0; lo=9
for _ in range(200000):
    p,q,r=1+rng.exponential(3),rng.normal()*4,rng.exponential(3)
    if p*r>=q*q and (p-1)*(r+1)>=q*q:
        v=p+r+2*q; lo=min(lo,v); bad+= v<(np.sqrt(p)-np.sqrt(p-1))**2-1e-9
print("   random search: smallest found %.4f, violations of the formula %d"%(lo,bad))
print("3. Causality: a line at W=uk has a pole at k=i*eta/u for w=i*eta. Light-cone causality needs none with |Im k|<eta/c, so u<=c.")
x=np.linspace(-60,60,60001); t=1.0
for uu in (0.5,1.0,3.0):                              # 1D slice of the response to a kick: -A u sin(uk t)/k -> box of half-width u t
    kk=np.linspace(1e-4,400,200000); y=[np.trapezoid(np.sin(uu*kk*t)/kk*np.cos(kk*X)*np.exp(-(kk/150)**2),kk)*uu/np.pi for X in (0.4,0.9,1.1,2.0)]
    print("   u=%.1fc: response at |x|/ct = 0.4,0.9,1.1,2.0: "%uu+" ".join("%.3f"%v for v in y))
