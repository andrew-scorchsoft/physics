# referee: scalar zero mode of the bare extremal hovering hole, infinite throat. phi = rho^{-1/2+nu(q)} g(x,theta) in throat, g regular at x=rho^gamma=0.
# lam(q) = lowest eigenvalue of  L_q g = lam W g  (W = A_t^2/N^2 weight >0).  lam=q^2 at threshold: solve  mu(q) - q^2 = 0
from scalar_ref import *
import scipy.linalg as sl
def nu2(D,q,r): k2=6+1/r**2; return .25+D*(D-3)/k2-q*q*(3+1/r**2)/k2**2
def lam(G,qf,D,q,nev=3):
    n2=nu2(D,q,G.R); nu=np.sqrt(max(n2,0)); QQ[0]=q*q; K,W=assemble(G,qf,D*(D-3.),cut=False,nu=nu)
    sh=-1.; lu=sl.lu_factor(K-sh*W); 
    rng=np.random.default_rng(0); X=rng.random((len(K),6))
    for it in range(40):
        X,_=np.linalg.qr(sl.lu_solve(lu,W@X))
    T=np.linalg.lstsq(X,sl.lu_solve(lu,W@X),rcond=None)[0]; th=np.linalg.eigvals(T); ev=sh+1/th
    ev=ev[np.argsort(abs(ev-sh))]; return ev,n2
def prof(G,qf,D,q):
    ev,n2=lam(G,qf,D,q); QQ[0]=q*q; K,W=assemble(G,qf,D*(D-3.),cut=False,nu=np.sqrt(max(n2,0))); s=ev[0].real+1e-9
    lu=sl.lu_factor(K-s*W); x=np.ones(len(K))
    for i in range(6): x=sl.lu_solve(lu,W@x); x/=np.abs(x).max()
    return ev[0],x*np.sign(x[np.abs(x).argmax()])
if __name__=='__main__':
    fn=sys.argv[1]; D=float(sys.argv[2]); G,qf,a,zh=load(fn); qb=qBF(G.R,D*(D-3.))
    print(f'{fn} R={G.R} a={a:.5f} qBF={qb:.5f} x_BF={qb/D:.5f}',flush=True)
    for x in map(float,sys.argv[3:]):
        ev,n2=lam(G,qf,D,x*D); print(f'  x={x} nu2={n2:+.5f}  lam:',np.array2string(np.sort_complex(ev)[:4],precision=5),flush=True)
