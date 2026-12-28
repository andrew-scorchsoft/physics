import numpy as np
rng=np.random.default_rng(1)
def ge(al,A,ph): e=A*np.exp(-al*ph); V=e.sum(); return V,(al*e).sum()/V,(al**2*e).sum()/V
bad=0;mn=9
for _ in range(200000):
    a,b=np.sort(rng.uniform(.3,5,2)); r=rng.uniform(0,.999)
    V,g,h=ge(np.array([a,b]),np.array([1,-r]),0); assert abs(h-((a+b)*g-a*b))<1e-6*max(1,abs(h))
    if h>=0: mn=min(mn,g*(a+b)/(a*b)); 
print('two terms: tachyon-free slope / [ab/(a+b)] min =',mn)
best=(9,)
for B in np.linspace(1,3,400):
    for C in np.linspace(.2,2,200):
        x=np.linspace(.01,5,200); V=x-B*x**2+C*x**3; V1=-(x-2*B*x**2+3*C*x**3); V2=x-4*B*x**2+9*C*x**3
        ok=(V>0)&(V2>=0)
        if V.min()>0 and ok.any():
            g=np.where(ok,np.abs(V1)/V,9); i=g.argmin(); 
            if g[i]<best[0]: best=(g[i],B,C,x[i],(V2/V)[i])
print('three terms (1,-2,+3): smallest |slope| with V">=0, V>0 everywhere:',best)
