"""D101. Numerical angle estimates using all multipoles through even L.
A Monte Carlo check of the nearest-score rule on a local patch, not a global risk calculation."""
import numpy as np
from scipy.special import eval_legendre, entr
from scipy.integrate import quad


def power(l):
    return (2*l+1)*quad(lambda x: (.5-entr(x)-entr(1-x))*eval_legendre(l,1-2*x),
                        0,1,epsabs=1.e-12,limit=400)[0]


def data(a,L,trials=2048):
    axis=np.array([0.,0.,1.])
    # Spiral grid around the true direction. Include the correct cell centre.
    i=np.arange(401)
    radii=5*np.sqrt(i/(len(i)-1))/np.sqrt(a)
    phi=np.pi*(3-np.sqrt(5))*i
    pts=np.column_stack([np.sin(radii)*np.cos(phi),np.sin(radii)*np.sin(phi),np.cos(radii)])
    dots=np.clip(pts@pts.T,-1,1)
    gram=sum(power(l)*eval_legendre(l,dots) for l in range(2,L+1,2))*a
    w,V=np.linalg.eigh(gram)
    assert w[0]>-1e-8*a
    keep=w>1e-13*a
    A=V[:,keep]*np.sqrt(w[keep])
    rng=np.random.default_rng(17)
    # Homodyne variance 1/4.
    score=gram[:,[0]]+.5*A@rng.normal(size=(len(A.T),trials))
    errors=radii[score.argmax(axis=0)]
    return np.quantile(errors*np.sqrt(a),[.5,.9])


if __name__=='__main__':
    for L in [2,4,8,16,32]:
        modes=sum(2*l+1 for l in range(2,L+1,2))
        print(L,modes,*(data(a,L) for a in (1e3,1e6)))
