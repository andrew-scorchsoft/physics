"""1. General version: any two branch shapes A1, A2 of a body, the other body its mirror image. S = 2E(A1,TA2)-E(A1,TA1)-E(A2,TA2) >= 0.
2. Parallel arms: the classical, blurred model CAN entangle with the normal sign, so the sign test needs arms in line.
3. P01: coherence time needed to pass negativity 0.0813, against any entanglement at all."""
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq
rng=np.random.default_rng(3)
def E(P,m,Q,n,mu):
    r=np.linalg.norm(P[:,None]-Q[None]*[1,1,-1],axis=2); return -(m[:,None]*n[None]*np.exp(-mu*r)/r).sum()
lo=9
for t in range(20000):
    k,l=rng.integers(1,6,2);P,Q=[np.c_[rng.normal(size=(j,2))*rng.uniform(.01,3),-rng.uniform(.01,2,j)] for j in (k,l)]
    m,n=rng.uniform(.05,1,k),rng.uniform(.05,1,l);mu=rng.choice([0,rng.uniform(0,5)])
    a,b,c=E(P,m,Q,n,mu),E(P,m,P,m,mu),E(Q,n,Q,n,mu);lo=min(lo,(2*a-b-c)/abs(b+c))
print("1. smallest S/|E| over 20000 random branch pairs:",f"{lo:.2e}")
U=lambda r:erf(r/2)/r if r>1e-6 else 1/np.sqrt(np.pi)
best=0
for D in np.geomspace(.05,5,60):
    for d in np.linspace(.01,5,500):
        c=2*U(d)-2*U(np.hypot(d,D));c0=2*U(0)-2*U(D)
        if c>c0/np.sqrt(2):best=max(best,d)
print("2. parallel arms, Gaussian blur: entangles with the NORMAL sign out to d =",round(best,2),"blur widths")
w=.0628
def neg(t,tau):
    s=np.array([1,-1]);R=np.zeros((4,4),complex);e=np.exp(-t/tau)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    R[2*a+b,2*c+d]=.25*np.exp(-1j*w*t/2*(s[a]*s[b]-s[c]*s[d]))*e**((a!=c)+(b!=d))
    T=R.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4);v=np.linalg.eigvalsh(T);return -v[v<0].sum()
print("3. check, no loss: N(2.6 s) =",round(neg(2.6,1e9),4))
mx=lambda tau:max(neg(t,tau) for t in np.linspace(.01,60,600))
print("   coherence time to pass 0.0813:",round(brentq(lambda x:mx(x)-.0813,16,200),1),"s;  to entangle at all (N>1e-4):",round(brentq(lambda x:mx(x)-1e-4,5,60),1),"s")
mxr=0
for D in np.geomspace(.05,5,60):
    for d in np.linspace(.02,3,300):
        c=2*U(d)-2*U(np.hypot(d,D));c0=2*U(0)-2*U(D)
        if c>c0/np.sqrt(2):mxr=max(mxr,c/(2/d-2/np.hypot(d,D)))
print("4. parallel arms, Gaussian blur: largest share of Newton's rate when entangling:",round(mxr,3))
