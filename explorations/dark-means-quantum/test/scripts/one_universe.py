"""1) A random constant: one run looks like lost coherence, repeated runs don't.
2) Two path qubits: a definite gravity-like phase against zero-mean joint noise."""
import numpy as np
rng=np.random.default_rng(1)
print("RANDOM CONSTANT. State (|0>+e^{i xi}|1>)/sqrt2, xi ~ N(0,1), read by X or Y")
print(f"  one run, averaged over universes: coherence |<X>+i<Y>| = {np.exp(-.5):.3f} (1 = pure)")
grid=np.linspace(-np.pi,np.pi,4001)
for N in (0,10,100,1000,10000):
    s=[];coh=[]
    for u in range(200):
        xi=rng.normal()
        lp=-grid**2/2
        if N:
            kx=rng.binomial(N//2,(1+np.cos(xi))/2); ky=rng.binomial(N//2,(1+np.sin(xi))/2)
            e=1e-300
            lp=lp+kx*np.log((1+np.cos(grid))/2+e)+(N//2-kx)*np.log((1-np.cos(grid))/2+e)
            lp=lp+ky*np.log((1+np.sin(grid))/2+e)+(N//2-ky)*np.log((1-np.sin(grid))/2+e)
        p=np.exp(lp-lp.max());p/=p.sum()
        coh.append(abs((p*np.exp(1j*grid)).sum()))
    print(f"  after {N:6d} runs, coherence of the next run given the record: {np.mean(coh):.4f}")

print("\nTWO PATH QUBITS. E = negativity, S = <X Z>+<Z X> type signed signal, best over local phases fixed at 0")
Z=np.diag([1.,-1]);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]])
pp=np.ones(4)/2
def neg(r):
    pt=r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4); w=np.linalg.eigvalsh(pt); return -w[w<0].sum()
def state(v,mean,var):
    d=v[:,None]-v[None,:]
    return np.outer(pp,pp)*np.exp(-1j*mean*d-var*d**2/2)
zz=np.diag(np.kron(Z,Z)); p11=np.array([0,0,0,1.])
sig=np.kron(Y,Z)+np.kron(Z,Y)
def show(t,r): print(f"  {t:58s} E={neg(r):.4f}  S={np.trace(r@sig).real:+.4f}")
show("definite phase 0.1 on ZZ (gravity-like)",state(zz,.1,0))
show("same, sign flipped",state(zz,-.1,0))
show("zero-mean noise on ZZ, variance 0.01",state(zz,0,.01))
show("zero-mean noise when both are in the near path, var 0.04",state(p11,0,.04))
r=np.outer(pp,pp)*np.exp(-1j*.1*(zz[:,None]-zz[None,:]))
for v in (.01,.04,.2):
    show(f"phase 0.1 plus near-pair noise, var {v}",r*np.exp(-v*(p11[:,None]-p11[None,:])**2/2))
