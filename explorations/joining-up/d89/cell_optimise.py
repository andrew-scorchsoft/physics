"""D89. Search sparse channels for low Bell negativity at fixed response and glow."""
import numpy as np
from scipy.optimize import minimize
from cell import measure


def optimise(states, single, r, x, heat):
    # Each link i->j represents coherence between the vacuum output i and matter output j.
    h,g = np.array(states).T
    d = len(h)
    i,j = np.where((h[None,:]-h[:,None] == 1) & (g[None,:]-g[:,None] == int(not single)))
    y = np.zeros((d,d))
    y[i,j] = np.sqrt(h[j] * (1 if single else g[j]))
    def unpack(z):
        return z[:d],z[d:2*d],z[2*d:]
    def floor(z):
        p,q,c = unpack(z)
        return np.r_[p[i]*q[j]-c*c, x-h@p, x-g@p, heat-g@(q-p)]
    def fixed(z):
        p,q,c = unpack(z)
        return np.array([p.sum()-1,q.sum()-1,c@y[i,j]-r])
    def obj(z):
        p,q,c = unpack(z)
        return np.maximum(0,np.hypot(p[j]-q[i],2*c)-p[j]-q[i]).sum()/4
    z = np.zeros(2*d+len(i))
    p,q,c = unpack(z)
    p[0], q[0], q[j[0]], c[0] = 1, 1-r*r, r*r, r
    res = minimize(obj,z,method='SLSQP',bounds=[(0,1)]*len(z),
                   constraints=[dict(type='ineq',fun=floor),dict(type='eq',fun=fixed)],
                   options=dict(maxiter=500,ftol=1e-11))
    if min(floor(res.x)) < -2e-8 or max(abs(fixed(res.x))) > 2e-8:
        print('Discard infeasible output')
        return
    # Build physical amplitudes, clipping tiny errors on the CP boundary.
    p,q,c = unpack(res.x)
    p,q = p/p.sum(),q/q.sum()
    v = np.zeros((d,2*d,2))
    v[np.arange(d),np.arange(d),0] = np.sqrt(p)
    v[j,i,1] = np.minimum(np.sqrt(q[j]),c/np.sqrt(np.maximum(p[i],1e-16)))
    v[np.arange(d),np.arange(d)+d,1] = np.sqrt(np.maximum(0,q-(v[:,:,1]**2).sum(axis=1)))
    s = measure(v,y,h,g)
    if abs(s[0]-r) > 2e-6 or abs(s[-1]-res.fun)>2e-6:
        print('Discard unstable boundary')
        return
    print('x, q, converged:',x,heat,res.success,'observed:',s,
          'r²/(1+Q_g) - n_h - 2N:',round(s[0]**2/(1+s[3])-s[1]-2*s[-1],8))


if __name__ == '__main__':
    for states, single in [([(j,0) for j in range(5)],True),
                           ([(j,j) for j in range(5)], False),
                           ([(i,j) for i in range(3) for j in range(3)],False)]:
        print(states)
        for heat in ([1.] if single else [.09,.5]):
            for x in (.0001,.01,.04,.06,.08):
                optimise(states,single,.3,x,heat)
