"""4D, density 1, Johnston's link kernel K = 1/(2 pi sqrt 6). Static ball |x| < R holds a steady source J = 1 and a potential V, for ever.
phi = K(J - V phi). Mean and spread of phi at elements with |x| < R/2, against time. q and A are the two numbers of Theorem 5."""
import numpy as np
from scipy.linalg import solve_triangular
c=1/(2*np.pi*6**.5); R=2.; mar=1.5; T=34.; NS=6; Vs=[0,.2,.5,1.,2.,4.,8.]; tb=np.arange(4,34,6); acc={V:[[] for _ in tb] for V in Vs}
for seed in range(NS):
    r=np.random.default_rng(seed); n=r.poisson(4/3*np.pi*(R+mar)**3*T); x=r.normal(size=(n,3)); x*=((R+mar)*r.random(n)**(1/3)/np.sqrt((x**2).sum(1)))[:,None]; t=np.sort(r.random(n)*T)
    d2=((x[:,None]-x[None])**2).sum(2); f=(((t[:,None]-t[None])**2>d2)&(t[:,None]>t[None])).astype(np.float32); rad=np.sqrt((x**2).sum(1)); s=rad<R
    L=(f*((f@f)<.5))[np.ix_(s,s)].astype(float); t=t[s]; rad=rad[s]
    for V in Vs:
        p=solve_triangular(np.eye(s.sum())+c*V*L,c*L.sum(1),lower=True)
        for i,a in enumerate(tb): acc[V][i]+=list(p[(rad<R/2)&(t>=a)&(t<a+6)])
print("static average at the centre with V = 0 should be R^2/2 =",R*R/2)
for V in Vs:
    q=2**.5*V*R*R/2; A=(.00517*V*V*2*np.pi*R*R)**.5
    print(f"V={V}: q={q:.2f} A={A:.3f} bound applies: {q+A<1} | mean, spread for windows from t={tb.tolist()}: ",*[f"{np.mean(a):.3g},{np.std(a):.2g}" for a in acc[V]])
