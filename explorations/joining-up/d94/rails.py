"""Kill test. Compare three readouts of the same noisy two-path state."""
import numpy as np
from scipy.special import entr

def trial(n,b,t):
    i=np.arange(n)
    z=1-2*(i+.5)/n
    phi=i*np.pi*(3-np.sqrt(5))
    dirs=np.array([np.sqrt(1-z*z)*np.cos(phi), np.sqrt(1-z*z)*np.sin(phi),z])
    x=np.clip((1-dirs.T@dirs)/2,0,1)
    np.fill_diagonal(x,0)
    K=np.exp(-b*(entr(x)+entr(1-x)))
    assert np.linalg.eigvalsh(K)[0]>-1e-9
    f=((1+z)/2)**2*np.exp(2j*phi)
    f/=np.linalg.norm(f)
    a=f[:,None]*f.conj()[None,:]*K
    # equal input arms, signal converted with amplitude t. Unconverted arm erased.
    d=n+1
    v=np.zeros((d*d,n),complex)
    v[1:d]=np.eye(n)/np.sqrt(2)
    v[d::d]=t*np.eye(n)/np.sqrt(2)
    rho=v@a@v.conj().T
    rho[0,0]+=(1-t*t)/2
    pt=rho.reshape(d,d,d,d).transpose(0,3,2,1).reshape(d*d,d*d)
    neg=-np.minimum(0,np.linalg.eigvalsh(pt)).sum()
    cross=2*rho[d::d,1:d]
    witness=np.trace(cross).real
    fixed=np.vdot(f,cross@f).real
    return witness,fixed,neg,np.trace(a@a).real
if __name__=='__main__':
    for n in [6,12,24]:
        for b in [0,.5,5,50,500]:
            print(n,b,*np.round(trial(n,b,.3),8))
