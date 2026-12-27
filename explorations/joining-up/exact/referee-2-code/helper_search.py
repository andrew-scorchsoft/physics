"""Second referee. Section 12's example: does the map species 2 -> species 1 entangle a helper when species 1 starts in ITS VACUUM (section 1's setting)?
Covariances with vacuum = 1. Channel x1 -> X x2 + noise Y. It can't entangle any helper iff Y + iJ + iXJX^T >= 0 (sqrt det Y >= 1 + det X, when det X > 0).
The field starts sharp (variance 0). Frequencies w1, w2 of the species are free. Species 1's vacuum is diag(1/w1, w1)."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
J=np.array([[0,1.],[-1,0]])
def chan(lam,sig,Om,w1,w2,t,s,shared=True):
    A=np.zeros((6,6)); A[0,1]=A[2,3]=A[4,5]=1; A[1,0]=-w1**2;A[3,2]=-w2**2;A[5,4]=-Om**2;A[1,4]=A[3,4]=A[5,0]=A[5,2]=-lam
    D=np.zeros((6,6)); D[np.ix_([1,3],[1,3])]=(lam**2/(2*sig))*np.ones((2,2)) if shared else (lam**2/sig)*np.eye(2); D[5,5]=2*sig
    E=expm(np.block([[-A,D],[np.zeros((6,6)),A.T]])*t); F=E[6:,6:].T; N=F@E[:6,6:]; X=F[:2,2:4]; Y=F[:2,:2]@np.diag([1/s,s])@F[:2,:2].T+N[:2,:2]; return X,Y
def margin(X,Y): return np.linalg.eigvalsh(Y+1j*J+1j*X@J@X.T)[0],np.linalg.eigvalsh(Y+1j*J-1j*X@J@X.T)[0]
def crit(X,Y): return np.sqrt(np.linalg.det(Y))-1-abs(np.linalg.det(X))
rng=np.random.default_rng(3)
for name,shared,vac in (("watches the sum, species 1 in its vacuum   ",True,True),("watches the sum, species 1 squeezed at start",True,False),("each on its own, species 1 in its vacuum    ",False,True)):
    def f(x):
        x=np.clip(x,-4,4); lam,sig,Om,w1,w2,t=np.exp(x[:6]); s=w1 if vac else np.exp(x[6])
        try:
            X,Y=chan(lam,sig,Om,w1,w2,t,s,shared); return crit(X,Y) if np.isfinite(Y).all() and abs(Y).max()<1e5 else 9
        except Exception: return 9
    best=min((minimize(f,rng.uniform(-1.5,1.5,7),method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-7,fatol=1e-10)) for _ in range(60)),key=lambda r:r.fun)
    x=np.clip(best.x,-4,4); p=np.exp(x[:6]); s=p[3] if vac else np.exp(x[6]); X,Y=chan(*p,s,shared); m=margin(X,Y)
    print(f"{name}: sqrt det Y - 1 - |det X| = {best.fun:+.4f} (negative: entangles a helper); det X = {np.linalg.det(X):+.3f}; eigenvalue tests: helper {m[0]:+.4f}, legal {m[1]:+.4f};  lam,sig,Om,w1,w2,t = {np.round(p,3)}, s = {s:.3f}")
