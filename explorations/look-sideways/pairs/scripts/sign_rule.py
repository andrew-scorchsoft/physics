"""Sign of the entangling phase. Units: G m^2 = 1, distances in smearing lengths or in d.
S(d,D) = 2V(d) - V(d+D) - V(d-D), V = -U. Newton, in line: S > 0. eps = S/S_Newton - 1.
A. classical (minimum noise): entangles only if |C(d)| > C(0)/sqrt2, C(d) = 2U(d)-U(d+D)-U(d-D), so S = -C(d).
B. quantum, positive spectral weights: U = 1/r + sum a_i exp(-m_i r)/r; spheres, and mirror-image lumps (unequal, off axis)."""
import numpy as np
from scipy.special import erf
rng=np.random.default_rng(1)
def C(U,d,D): return 2*U(d)-U(d+D)-U(abs(d-D))
newton=lambda r:1/r
def gauss(r):                       # each body blurred with width s=1
    r=np.asarray(r,float); return np.where(r<1e-6,1/np.sqrt(np.pi),erf(r/2)/np.where(r<1e-6,1,r))
print("A. Gaussian blur, minimum noise. d in blur widths")
best=0; eps=[]; signs=set()
for D in np.geomspace(1e-2,3,60):
    for d in np.linspace(D+1e-3,6,1500):
        c,c0=C(gauss,d,D),C(gauss,0.,D)
        if abs(c)>c0/np.sqrt(2):
            best=max(best,d); eps.append(-c/(-C(newton,d,D))-1); signs.add(np.sign(-c))
print("  largest entangling d =",round(best,3),"; S sign when entangling:",signs,"(Newton +1); eps from",round(min(eps),4),"to",round(max(eps),4))
print("B. positive exchange: smallest eps over random spectra")
def pairU(P,m1,Q,m2,mass,shift):
    r=np.linalg.norm(P[:,None]-Q[None]-np.array([0,0,shift]),axis=2); return (m1[:,None]*m2[None]*np.exp(-mass*r)/r).sum()
lo=9;neg=0;n=0
for t in range(4000):
    k=rng.integers(2,7); P=np.c_[rng.normal(size=(k,2))*rng.uniform(.01,5),-rng.uniform(0,1,k)*rng.uniform(.01,2)]   # body at z<=0
    m=rng.uniform(.05,1,k); Q=P*np.array([1,1,-1])                                                                   # its mirror image, z>=0
    gap=rng.uniform(.01,1.); D=rng.uniform(.01,.98)*gap
    f=lambda mu:np.array([pairU(P,m,Q,m,mu,s) for s in (gap,gap+D,gap-D)])@np.array([2,-1,-1.])
    s0=-f(0.); n+=1
    a=rng.exponential(1,4)*10**rng.uniform(-2,2,4); mu=10**rng.uniform(-2,1,4)
    s=s0+sum(-ai*f(x) for ai,x in zip(a,mu)); neg+=(s0<=0); lo=min(lo,(s-s0)/s0)
print(f"  {n} random mirror pairs, any shape: Newton S<=0 in {neg}; smallest eps = {lo:.2e} (theorem: S_N>0, eps>=0)")
print("C. controls. Same test, one weight negative (ghost), or not mirror images")
lo=9;neg=0
for t in range(4000):
    k=4;P=np.c_[rng.normal(size=(k,2))*3,-rng.uniform(0,1,k)*.3];Q=np.c_[rng.normal(size=(k,2))*3,rng.uniform(0,1,k)*.3]
    m=rng.uniform(.05,1,k);m2=rng.uniform(.05,1,k);gap=.5;D=.3
    f=lambda mu:np.array([pairU(P,m,Q,m2,mu,s) for s in (gap,gap+D,gap-D)])@np.array([2,-1,-1.])
    neg+=(-f(0.)<=0)
print(f"  non-mirror pairs with the wrong sign under plain Newton: {neg} of 4000")
g=lambda r:(1-(4/3)*np.exp(-r)+(1/3)*np.exp(-2*r))/r
print("  Stelle-type ghost, eps at d=0.5,1,3 (m2 d):",[round(C(g,d,.1)/C(newton,d,.1)-1,3) for d in (.5,1,3)])
v=lambda r:(1-1.5*np.exp(-r))/r
print("  gauged B-L vector, 1.5 x gravity, eps:",[round(C(v,d,.1)/C(newton,d,.1)-1,3) for d in (.5,1,3)])
