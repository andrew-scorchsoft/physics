"""Own checks of B1 (chances for the COUNTS, not just the field) and B3 (constants)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
av=lambda f:quad(f,-1,1,epsabs=1e-13)[0]/2
def moments(r):              # massless field, s=1, observers u and o at rapidity r. common factors dropped
    un=lambda x:np.cosh(r)-np.sinh(r)*x; A=lambda x:un(x)**2+1
    return av(lambda x:1/(2*A(x))),av(lambda x:un(x)/(2*A(x)**2)),av(lambda x:np.sqrt(np.pi)/(4*A(x)**1.5)*2)   # QQ, PP, [Q,P]/i
Q0,P0,k=moments(0.); a=np.sqrt(Q0/P0)
print("mean count",np.sqrt(Q0*P0)/k-.5,"target",1/np.sqrt(np.pi)-.5)
rng=np.random.default_rng(1)
for v in (.81,.9,.99,.9999):
    r=np.arctanh(v); Qr,Pr,kr=moments(r); c=kr/k        # [a_u,a_o^dag]=c, [a_u,a_o]=0
    # covariance (vacuum=1/2) of q=Q/sqrt(k a), p=P sqrt(a/k) for u,o
    Vq=np.array([[Q0,Qr],[Qr,Q0]])/(k*a); Vp=np.array([[P0,Pr],[Pr,P0]])*a/k
    e=np.array([[1,1],[1,-1]])/np.array([[np.sqrt(2*(1+c))],[np.sqrt(2*(1-c))]])     # orthonormal modes
    m=np.array([[1,1],[1,-1]])/np.sqrt(2)@e; Vq,Vp=m@Vq@m.T,m@Vp@m.T                 # N_u-N_o = sqrt(1-c^2)(n1-n2)
    th=np.linspace(0,2*np.pi,4001)[:-1]; 
    def chi(t):
        z=np.exp(1j*np.array([t,-t])); X=np.diag((1+z)/2); Y=np.diag(1-z)
        return np.linalg.det(X+Y@Vq),np.linalg.det(X+Y@Vp)
    d=np.array([chi(t) for t in th]); ph=np.unwrap(np.angle(d),axis=0); G=1/np.sqrt(np.abs(d).prod(1))*np.exp(-.5j*ph.sum(1))
    tie=G.mean().real; no=(1+tie)/2
    print(f"v={v}: closed C={2*np.arctan(np.tanh(r/2))/np.sinh(r):.4f} mine={Qr/Q0:.4f}; counts: chance of a tie {tie:.4f}, chance N_u<=N_o {no:.4f}, three-observer sum {3*no:.4f} (not 1.5)")
g=lambda s:s*np.sqrt(4-s*s)-s
s=np.linspace(0,2**.5,2000001); i=g(s).argmax(); print("B3 threshold e*",g(s[i])/3,"at s=",s[i])
for e in (.01,.05,.1,.2,.245):
    s1=brentq(lambda x:g(x)-3*e,0,s[i]); print(f" e={e}: null rotation bound s1={s1:.3f}, all-boost bound 4s1+3e={4*s1+3*e:.3f} (2 is no information); contraction proof gives {3*e:.3f}")
