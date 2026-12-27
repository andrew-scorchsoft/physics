"""Two oscillators coupled by H = K x_A x_B (hbar = 1).
A share g2 of the pull is carried by a quantum field, the rest by a measured, fed-back classical signal
whose noise is the least allowed. Checks:
 1. least noise of a feedback link, by direct minimisation;
 2. the entangling threshold depends only on total pull and total noise, not on how the pull is split;
 3. entangling rate for the split theory; 4. a feedback link that cancels the quantum pull."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

def EN(V):                                   # log-negativity of two modes (vacuum = 1/2)
    A,B,C=V[:2,:2],V[2:,2:],V[:2,2:]
    d=np.linalg.det(A)+np.linalg.det(B)-2*np.linalg.det(C)
    nu2=(d-np.sqrt(max(d*d-4*np.linalg.det(V),0)))/2
    return max(0.,-np.log(2*np.sqrt(nu2)))

def evolve(K,DA,DB,DAB,t,s):                 # d<p^2>/dt = 2D ; order xA,pA,xB,pB ; s = <x^2>
    A=np.zeros((4,4)); A[1,2]=A[3,0]=-K
    N=np.zeros((4,4)); N[1,1],N[3,3],N[1,3],N[3,1]=2*DA,2*DB,2*DAB,2*DAB
    V0=np.diag([s,1/(4*s)]*2)
    M=np.block([[A,N],[np.zeros((4,4)),-A.T]]); E=expm(M*t); F=E[:4,:4]
    return F@V0@F.T+E[:4,4:]@F.T

# 1. Feedback: measure x_A with white record noise S (back-action D = 1/(8S)); push B by K*(record):
#    adds D = K^2 S/2 on B. Same the other way round. Minimise the total on each side.
for K in (1.,.3):
    r=minimize_scalar(lambda S:1/(8*S)+K*K*S/2,bounds=(1e-3,1e3),method='bounded',options=dict(xatol=1e-10))
    print(f"least feedback noise for pull {K}: D = {r.fun:.6f}, expected K/2 = {K/2}")

# 2. Threshold by brute force over squeezings and short times, against 4 D_A D_B = K^2 + 4 D_AB^2
def entangles(K,DA,DB,DAB):
    return any(EN(evolve(K,DA,DB,DAB,t,s))>1e-13 for s in np.logspace(-1,4,26) for t in np.logspace(-6,-2,9))
bad=0; rng=np.random.default_rng(1); n=0
for _ in range(400):
    K=rng.uniform(.2,2); DA=rng.uniform(.02,1.5); r=rng.uniform(-.9,.9)
    DB=DA                                  # equal masses, symmetric squeezing is then enough
    pred=4*DA*DB<K*K+4*(r*DA)**2
    if abs(4*DA*DB/(K*K+4*(r*DA)**2)-1)<.05: continue
    n+=1; bad+= entangles(K,DA,DB,r*DA)!=pred
print(f"threshold formula: {n} random cases, {bad} disagreements")

# 3. Split theory: total pull always K=1, noise is the least the classical share needs
print(" g2   noise D   entangling rate (short time, in units of the pull; should equal g2)")
for g2 in (0,.01,.1,.5,.9,1.):
    D=(1-g2)/2; s,t=200.,1e-7
    print(f"{g2:5.2f} {D:7.3f}   {EN(evolve(1.,D,D,0,t,s))/t/(2*s):12.5f}")
# 4. Cancel the quantum pull with a feedback link of strength -1: total pull 0, noise 1/2
print("cancelling feedback entangles?",entangles(0.,.5,.5,0.)," (and the masses no longer attract)")
# With no pull and any noise, never entangles; with -1 link then a second +1 link, noise doubles:
print("cancel, then restore the pull classically, entangles?",entangles(1.,1.,1.,0.))
