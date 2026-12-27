"""Independent checks of RATES.md. Uses NumPy only."""
import numpy as np


def check(m,pair):
    i = np.arange(m*m+2)
    p = np.array([2.**(-i), np.exp(-i/m)/m**2])
    p /= p[:,:-1].sum()
    h = i[:-1]
    g = h + np.array([[0],[m]])
    q = p[:,1:] * (h+1)
    if pair:
        q /= (g+1)
    q /= q.sum()
    p = p[:,:-1]
    c = np.sqrt(p[:,1:]*q[:,:-1])
    c[1,m:2*m] *= 1+1/(20*m)
    assert np.all(c*c <= (1+1e-12)*p[:,:-1]*q[:,1:])
    w = np.sqrt(h[1:]*(g[:,1:] if pair else 1))
    r = (w*c).sum()
    x = (p*h).sum()
    H = 1+(q*g).sum() if pair else 1
    gap = r*r/H - x
    t = p[:,1:]+q[:,:-1]
    den = np.hypot(p[:,1:]-q[:,:-1],2*c)+t
    neg = np.divide(np.maximum(c*c-p[:,1:]*q[:,:-1],0),den,
                    out=np.zeros_like(c),where=den>0).sum()
    print('pair',pair,'m',m,'m*gap',round(m*gap,7),'m²*N (flags)',round(m*m*neg,7))
    assert gap > 0 and gap < .02/m and neg < .006/m**2
    if m > 14:
        return
    # No formula for the eigenvalues here. Build both ladder blocks directly.
    total = 0
    for k in range(2):
        R = np.diag(c[k],-1)
        P,Q = np.diag(p[k]),np.diag(q[k])
        rho = np.block([[P,R.T],[R,Q]])/2
        assert np.linalg.eigvalsh(rho).min() > -1e-12
        pt = np.block([[P,R],[R.T,Q]])/2
        total -= np.minimum(0,np.linalg.eigvalsh(pt)).sum()
        if k == 0:
            both = pt
        else:
            both = both+pt
    assert abs(total-neg) < 1e-12
    if not pair:
        direct = -np.minimum(0,np.linalg.eigvalsh(both)).sum()
        print('  m²*N (no flags)',round(m*m*direct,7))
        assert direct <= neg+1e-12 and direct > 0


if __name__ == '__main__':
    for pair in [False,True]:
        for m in [10,14,20,40,80,160]:
            check(m,pair)
