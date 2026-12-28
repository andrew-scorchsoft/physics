import numpy as np
from math import pi, sqrt
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erfc
d=np.load('stab.npz'); th=d['th']; sig=d['sig']; S=d['S']
I=RegularGridInterpolator((th,sig),S)
def Sval(theta,s):
    a=np.mod(theta,2*pi); a=np.where(a>pi,2*pi-a,a); a=np.clip(a,th[0],th[-1])
    s=np.minimum(s,sig[-1]); return I(np.stack([a,np.full_like(a,s)],-1))
x=np.linspace(-5,5,801); wx=np.exp(-x*x/2); wx/=wx.sum()
def S1(t,c):  # h ~ N(0,1/4)
    return (wx*Sval(t*t*0.5*x, t*c)).sum()
X1,X2=np.meshgrid(x,x,indexing='ij'); W=np.outer(wx,wx)
def S2(t,c):  # h_+, h_- independent N(0,1/4); min of the two sector values
    a=Sval(t*t*0.5*x,t*c)
    return (W*np.minimum(a[:,None],a[None,:])).sum()
ts=np.linspace(0.3,12,469)
for c in ():#,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.5,0.6,0.7):
    v1=[S1(t,c) for t in ts]; v2=[S2(t,c) for t in ts]
    i1=int(np.argmax(v1)); i2=int(np.argmax(v2))
    print(f"c={c}: joint control max {v1[i1]:.4f} at t={ts[i1]:.2f} | two halves (sign-flip relaxation) max {v2[i2]:.4f} at t={ts[i2]:.2f} | rigorous tail bounds 2+{(2*sqrt(2)-2)*erfc(2*sqrt(2)*c*c):.3g}, 2+{(2*sqrt(2)-2)*erfc(2*sqrt(2)*c*c)**2:.3g}")
print("refine")
ts=np.linspace(0.05,4,396)
for c in np.arange(0.20,0.32,0.01):
    v1=np.array([S1(t,c) for t in ts]); v2=np.array([S2(t,c) for t in ts])
    print(f"c={c:.2f}: joint {v1.max():.4f} (t={ts[v1.argmax()]:.2f}) two-halves-PPT {v2.max():.4f} (t={ts[v2.argmax()]:.2f})")
