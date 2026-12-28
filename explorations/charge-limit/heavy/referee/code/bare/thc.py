# critical charge x_c(R) of the bare hole: lowest lam(x)=0 (nu^2>0), or 'throat first' if lam(qBF)>0
from thr import *
from scipy.optimize import brentq
def xc(G,qf,D):
    xb=qBF(G.R,D*(D-3.))/D; f=lambda x: np.sort_complex(lam(G,qf,D,x*D)[0])[0].real
    fb=f(xb*(1-1e-9))
    if fb>0: return None,fb,xb
    lo=xb*.97
    return brentq(f,lo,xb*(1-1e-9),xtol=1e-7),fb,xb
if __name__=='__main__':
    for fn in sys.argv[2:]:
        G,qf,a,zh=load(fn)
        for D in map(float,sys.argv[1].split(',')):
            x,fb,xb=xc(G,qf,D); n2=nu2(D,x*D,G.R) if x else 0
            print(f'{fn} R={G.R:.5g} a={a:.5f} D={D:g} x_BF={xb:.6f} lam(BF)={fb:+.4f} x_c={x} nu2(x_c)={n2:.5f}',flush=True)
