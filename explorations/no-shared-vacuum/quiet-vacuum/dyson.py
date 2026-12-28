"""Prediction for the size of the link noise on smooth averages, no free parameters. New code.
Noise kernel N = links - exp(-V). To leading order its entries are independent, with variance kappa^2 p(1-p), p = exp(-V).
Smoothed on both sides by a Gaussian of width sig, the large random matrix obeys (z = iy)
   b(X,k) = 1/(y + g(k) B(X)),  B(X) = int dY var(X,Y) int d^4q/(2pi)^4 g(q) b(Y,q),  g(k)=exp(-sig^2 k^2)
and tr|N|/volume = average over X of (2/pi) int_0^inf dy int d^4k/(2pi)^4 gB/(y+gB).
Returned: noise floor = tr|N|/(2 volume), in units of the ordinary vacuum value 1/(16 pi^2 sig^2).
Everything scales: floor/vacuum = c * kappa * sqrt(var) / sig^4."""
import numpy as np
from math import pi
from scipy.special import erf
K=1/(2*pi*6**.5); v=pi/24; S=6**.5
x,wx=np.polynomial.laguerre.laggauss(40)             # s = sig^2 k^2, d^4k/(2pi)^4 = H0 * s ds with H0 = 1/(16 pi^2 sig^4)
ln=np.linspace(-9,6,241); Y=np.exp(ln); wy=np.gradient(ln)*Y
s_=np.linspace(0,30,3001)[1:]-.005; ds=.01          # plain grid in s for the k integral
g=np.exp(-s_); wk=s_*ds
def solve(eta,vol):
    """eta[i,j] = variance kernel times cell volume of j; vol[i] = cell volumes. Units: H0=1. Returns int |lambda| per volume."""
    B=np.sqrt(np.maximum(eta.sum(1),1e-30)); sc=np.sqrt((vol@eta.sum(1))/vol.sum()); out=0
    for y,w in zip(Y[::-1]*sc,wy[::-1]*sc):
        for it in range(400):
            f=(wk*g/(y+np.outer(B,g))).sum(1); Bn=eta@f
            if abs(Bn-B).max()<1e-6*(abs(B).max()+1e-12): B=Bn; break
            B=np.sqrt(np.maximum(B*Bn,1e-300))
        G=np.outer(B,g); out+=w*(vol@((wk*G/(y+G)).sum(1)))/vol.sum()
    return 2/pi*out                                   # (2/pi) int dy lambda^2/(lambda^2+y^2)
def slab(n=60):
    u=(np.arange(n)+.5)/n; return solve(2*pi*S*abs(u[:,None]-u[None])/n,np.ones(n)/n)   # kappa=T=1
def var_ang(dt,r,R):                                  # int dcos p(1-p), exact in the shape of the shell
    lo=np.maximum(dt**2-(r+R)**2,0); hi=np.maximum(dt**2-(r-R)**2,0)
    F=lambda s,a:np.sqrt(pi/(4*a*v))*erf(np.sqrt(a*v)*s)
    return ((F(hi,1)-F(lo,1))-(F(hi,2)-F(lo,2)))/(2*r*R)
def diamond(T,n=26):
    h=T/2/n; t=(np.arange(-n,n)+.5)*h; r=(np.arange(n)+.5)*h; a,b=[q.ravel() for q in np.meshgrid(t,r,indexing='ij')]; k=b<T/2-abs(a)-1e-9; a,b=a[k],b[k]
    vol=4*pi*b*b*h*h; m=4; o=(np.arange(m)+.5)/m-.5   # average over sub-cells
    eta=np.zeros((len(a),)*2)
    for i in o:
        for j in o: eta+=2*pi*h*h*(b+j*h)[None]**2*var_ang(abs(a[None]+i*h-a[:,None]),b[:,None],b[None]+j*h)/m**2
    return solve(eta,vol),(vol@eta.sum(1))/vol.sum(),(vol@eta.sum(1)**2)/vol.sum()
if __name__=="__main__":
    c=slab(); d=2*pi*S/3
    print(f"slab: noise floor/vacuum = {c/2*1:.4f}*[kappa T H0^(1/2)... see below]")
    # tr|N|/vol = kappa T sqrt(H0) * H0 * c ; half of it over sig^2 H0 ; sqrt(H0)=1/(4 pi sig^2)
    print(f"slab: noise floor/vacuum = {c/(8*pi):.4f} kappa T/sig^4 = {c/(8*pi)*K:.5f} T/sig^4   (proved limits .124 and .3605 kappa T/sig^4)")
    for T in (7.86,9.35,11.12,13.22,15.72,18.70,22.24,26.4,31.4):
        c,m1,m2=diamond(T)
        lo=.5*m1**1.5/np.sqrt(2*m2)*(1/(2*pi)); hi=.5*4*m1**.5/(4*pi)
        print(f"diamond T={T}: links/point (centred) {m1:.1f}, kappa*rms {K*m1**.5:.3f}, noise floor/vacuum*sig^4 = {K*c/(8*pi):.4f}  limits {K*lo:.4f} {K*hi:.4f}",flush=True)
