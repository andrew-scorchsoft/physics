exec(open('t3.py').read().split("def energy")[0].split("w=1\n")[0])
from gen2 import *
src=open('t3.py').read(); body="def energy"+src.split("def energy")[1].split("print('type")[0]
old=body[body.index("    g,wg="):body.index("    MU,NU=")]
new="""    def ld(tmax,N): # nodes on (0,pi), double-exponential near both ends
        t=np.linspace(-tmax,tmax,N); hh=t[1]-t[0]; q=np.pi/2*np.sinh(t); y=1/(1+np.exp(-2*q)); return np.pi*y,hh*np.pi*2*y*(1-y)*np.pi/2*np.cosh(t)
    nu,wn=ld(2.6,N); t=np.linspace(-9,3.3,N); mu=np.exp(t); wm=(t[1]-t[0])*mu; mu=np.minimum(mu,30)
"""
exec(body.replace(old,new))
rng=np.random.default_rng(5)
print('typ | 2pi vMv | E+int|du-|^2 (N=300) | (N=600) | E')
for k in range(9):
    kind='BDM'[k%3]
    while True:
        s=sample2(rng,2,kind,'opt')
        if s is None: continue
        typ,h,G,X=s
        if minmu(h,G,X)[0]>.5 and np.linalg.norm(h)*np.linalg.norm(X[0]-X[1])/np.linalg.norm(G)<30: break
    V=frames(G,typ); v=np.array([f@rng.normal(size=f.shape[1]) for f in V]); r=[energy(typ,h,G,X,v,N) for N in(300,600)]
    print(typ,2*np.pi*v.ravel()@Mmat(h,G,X)@v.ravel(),r[0][0]+r[0][1],r[1][0]+r[1][1],r[1][0])
