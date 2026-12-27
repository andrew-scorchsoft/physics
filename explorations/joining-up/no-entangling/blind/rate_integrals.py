"""Vacuum creation rate at lowest order against a momentum cut-off.
Units m1=m2=1; F(s)=1/(s+c)-type numbers only matter through |F|, gamma on the hyperboloid."""
import numpy as np
from scipy.integrate import quad
def shell(k,P,s=9.): return quad(lambda q:4*np.pi*q*q/(2*np.sqrt(q*q+s))*k(q),0,P,limit=800,points=[1,10,100][:sum(P>x for x in(1,10,100))])[0]
F=1.;Ps=[10,100,1000,10000]
def row(n,k): print("%-66s"%n+" ".join("%10.3g"%shell(k,P) for P in Ps))
print("integral over the hyperboloid p^2=9 of least K1+K2, up to |p| =",Ps)
row("no drag, any noise: K1+K2>=|F|",lambda q:F)
row("covariant source drag gamma=5: K2 chosen 0, K1=F^2/2gamma",lambda q:F*F/10)
def tilt(q):   # K2 dies fast in one frame, K1 pays
    k2=np.exp(-min(q,700)); return k2+F*F/(np.sqrt(k2)+np.sqrt(k2+.2))**2
row("frame-dependent noise, K2=exp(-|p|), gamma=0.1",tilt)
def tilt2(q): u=1+q**3; return F/4*(u+1/u)
row("frame-dependent noise, K2=F u/4, K1=F/(4u), no drag, sum",tilt2)
row("   same, species 1 (receiver) alone: finite",lambda q:F/4/(1+q**3)/(1+q))
row("NON-covariant drag gamma=1+|p|^5: finite",lambda q:F*F/2/(1+q**5))
row("NON-covariant causal F with form factor exp(-|p|): finite",lambda q:F*np.exp(-min(q,700)))
