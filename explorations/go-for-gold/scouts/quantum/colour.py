"""Does noise only matter at the frequency used?  Two oscillators (m=hbar=Omega=1), coupling K x1 x2, each with a local
classical Lorentzian force noise S(w)=S0/(1+(w tau)^2) (two-sided).  White-noise rule: separable if S>=K.
Start in a product of squeezed states, evolve covariance incl. noise variables, print the best log-negativity over time/squeezing."""
import numpy as np
from scipy.linalg import expm
def EN(V):
    P=np.diag([1,1,1,-1.]); J=np.array([[0,1],[-1,0]]); Om=np.kron(np.eye(2),J)
    v=np.abs(np.linalg.eigvals(1j*Om@P@V@P)).min(); return max(0,-np.log2(2*v))
def best(K,S0,tau):
    # vars x1 p1 x2 p2 n1 n2 ; dn=-n/tau dt + sqrt(S0)/tau dW ; dp=-x-K x' + n
    A=np.zeros((6,6)); A[0,1]=A[2,3]=1; A[1,0]=A[3,2]=-1; A[1,2]=A[3,0]=-K; A[1,4]=A[3,5]=1; A[4,4]=A[5,5]=-1/(tau or 1)
    D=np.zeros((6,6)); D[4,4]=D[5,5]=S0/(tau or 1)**2
    if tau==0: A=A[:4,:4]; D=np.diag([0.,S0,0,S0])
    d=len(A); dt=0.05/K; n=60; M=np.zeros((2*d,2*d)); M[:d,:d]=-A; M[:d,d:]=D; M[d:,d:]=A.T
    E=expm(M*dt); F=E[d:,d:].T; Q=F@E[:d,d:]
    b=(0,0,0)
    for r in np.linspace(0,8,41):
        for ph in (0,1):   # both squeezed the same way / opposite ways
            v=np.diag([np.exp(r),np.exp(-r),np.exp((-1)**ph*r),np.exp(-(-1)**ph*r)]+[0]*(d-4))/2
            if tau: v[4,4]=v[5,5]=S0/(2*tau)
            for i in range(n):
                v=F@v@F.T+Q; e=EN(v[:4,:4])
                if e>b[0]: b=(e,r,(i+1)*dt)
    return b
K=1e-3
for tau in (0,30.):
    print("noise correlation time",tau)
    for ratio in (0.3,0.7,0.9,0.97,1.03,1.1,1.5):
        S0=ratio*K*(1+tau**2)   # fixes S(Omega)=ratio*K
        print("  S(Omega)/K=%.2f  S(0)/K=%8.1f  best E_N=%.4g (r=%.1f,t=%.0f)"%((ratio,S0/K)+best(K,S0,tau)))
