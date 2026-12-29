"""D259 referee: Theorem 2's sign is set by whether h_0i is even or odd under the reflection.
Reflection-positive chain as in like_pairs.py part 2, plus a momentum-coupled quantum pair.
1 real source exp(+sJh): F(+-) >= mean[F(++),F(--)]      (THEOREM.md)
2 imaginary source exp(+isJh), same positive weight: F(++) >= F(+-) in modulus (Einstein's sign)
3 massive spin-2 style exchange: static response of h_0i = d_j pi_ij, H0 = pi^2/2 + (div pi)^2/2m^2 (local, stable)"""
import numpy as np
rng=np.random.default_rng(7); lo=[np.inf,np.inf]
for _ in range(4000):
    m=6; W=rng.normal(size=(m,m))*2; V=rng.normal(size=m); B=rng.normal(size=(m,3)); T=np.exp(B@B.T)
    J=rng.normal(size=m); O=rng.normal(size=(m,m)); w=np.exp(W+V[:,None])
    for i,c in enumerate((1,1j)):
        h=lambda s:(w*np.exp(c*s*J[:,None]*O)).sum(0)
        Z=lambda s,t:(h(s)@T@h(t))
        zpm,zpp=Z(1,-1),Z(1,1)
        assert abs(zpm.imag)<1e-9*abs(zpm)
        if i==0: lo[0]=min(lo[0],0.5*np.log(zpp*Z(-1,-1))-np.log(zpm))
        else: assert zpm.real>0; lo[1]=min(lo[1],np.log(zpm.real)-np.log(abs(zpp)))
print("1 real source:      min of F(+-)-mean[F(++),F(--)] =",lo[0]); assert lo[0]>-1e-10
print("2 imaginary source: min of F(++)-F(+-)             =",lo[1]); assert lo[1]>-1e-10
# 3: E = pi^2/2 + (div pi)^2/2m^2 - J div pi/m  (per component of J).  Minimise by a linear solve in Fourier space.
n=48;k=2*np.pi*np.fft.fftfreq(n);K=np.meshgrid(k,k,k,indexing='ij');lap=sum(2-2*np.cos(q) for q in K)
x=np.arange(n)-(n-1)/2;X,Y,Z_=np.meshgrid(x,x,x,indexing='ij')
ball=lambda z0:(X**2+Y**2+(Z_-z0)**2<=9).astype(float)
for M in (0.1,0.3):
    e=[]
    for t in (1,-1):
        om=ball(-6)+t*ball(6); s2=sum(abs(np.fft.fftn(j))**2 for j in (-Y*om,X*om))
        e.append(-0.5*(s2*lap/(lap+M*M)).sum()/n**3)
    print(f"3 m={M}: E(parallel)-E(antiparallel) = {e[0]-e[1]:+.4f}; both energies negative (concave): {max(e)<0}")
    assert e[0]>e[1] and max(e)<0
