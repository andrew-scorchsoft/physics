"""D89. Explicit two-input channels and Bell tests. Python 3, NumPy, SciPy."""
import numpy as np

rng = np.random.default_rng(8912)


def measure(v, y, h, g):
    # v[b,e,i] is the output amplitude on signal b and discarded system e for input i.
    d = len(h)
    w = v.reshape(-1, 2)
    assert np.max(abs(w.conj().T @ w - np.eye(2))) < 1e-10
    bell = v.transpose(2, 0, 1).reshape(2*d, -1) / np.sqrt(2)
    rho = bell @ bell.conj().T
    pt = rho.reshape(2,d,2,d).transpose(2,1,0,3).reshape(2*d,2*d)
    r = abs(2*np.trace(y @ rho[d:,:d]))
    p, q = 2*rho.diagonal().real.reshape(2,d)
    n = -np.minimum(np.linalg.eigvalsh(pt),0).sum()
    return np.array([r, p@h, p@g, q@g, n])


def link(labels, lo, hi, p, q, weight):
    # Both inputs can leave a common environment label or go separately to vacuum.
    h, g = np.array(labels).T
    d = len(h)
    v = np.zeros((d,3,2))
    v[lo,0,0], v[hi,0,1] = np.sqrt([p,q])
    v[0,1,0], v[0,2,1] = np.sqrt([1-p,1-q])
    y = np.zeros((d,d))
    y[lo,hi] = weight
    return measure(v,y,h,g)


def rand(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def dilations(mem, count, r, pair):
    # Impose a dark first column and a chosen interference amplitude.
    # Choose everything left at random, including arbitrary memory phases.
    h, g = np.indices((3,3)).reshape(2,-1)
    a = np.diag(np.sqrt([1,2]),1)
    y = np.kron(a, a if pair else np.eye(3))
    j = 4 if pair else 3
    lo = np.inf
    for _ in range(count):
        u = rand((len(h),mem))
        u[0,0] = u[j,0] = 0
        u *= np.sqrt(1-r*r) / np.linalg.norm(u)
        u[j,0] = r
        v = np.zeros((len(h), mem, 2), complex)
        v[0,0,0], v[:,:,1] = 1, u
        s = measure(v,y,h,g)
        assert abs(s[0]-r) < 1e-12 and s[1]==s[2]==0
        lo = min(lo,s[-1])
    return lo


def control(m, trials, r):
    # A uniform mixed register selects joint kicks. Each branch leaves that
    # register value untouched. Only its marginal has to be returned.
    h,g = np.indices((2,2)).reshape(2,-1)
    y = np.zeros((4,4))
    y[0,3] = 1
    lo = np.inf
    for _ in range(trials):
        shifts = rand(m)
        shifts -= shifts.mean()
        shifts *= rng.random()*(1-r)/np.max(abs(shifts))
        v = np.zeros((4,m,3,2),complex)
        v[0,:,0,0] = 1
        v[3,:,0,1] = r+shifts
        u = rand((4,m,2))
        u *= np.sqrt((1-abs(r+shifts)**2)/np.sum(abs(u)**2,axis=(0,2)))[None,:,None]
        v[:,:,1:,1] = u
        s = measure(v.reshape(4,-1,2)/np.sqrt(m),y,h,g)
        assert abs(s[0]-r)<1e-12 and s[1]==s[2]==0
        lo = min(lo,s[-1])
    return lo


def main():
    print('r  n_h(vac)  n_g(vac)  n_g(psi)  negativity')
    for r in (.01,.1,.3,.5,.9,1):
        for pair in (0,1):
            s = link([(0,0),(1,pair)],0,1,1,r*r,1)
            print('loss',pair,s)
            assert abs(s[-1]-r*r/2) < 1e-12
    for m in (2,3,10,100,10**6):
        s = link([(0,0),(0,m-1),(1,m)],1,2,1,.09/m,np.sqrt(m))
        print('one-sided',m,s)
        s = link([(0,0),(m-1,m-1),(m,m)],1,2,.3/m,.3/m,m)
        print('balanced',m,s)
    for m in (2,4,8):
        print('controlled',m,control(m,500,.3))
    for pair in (False,True):
        for mem in (2,5,16):
            print('dark',pair,mem,dilations(mem,1000,.3,pair))


if __name__ == '__main__':
    main()
