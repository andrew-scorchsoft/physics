import numpy as np
from math import pi
exec(open('corner2.py').read().split("x=np.linspace")[0])
exec(open('thr.py').read().split("x=np.linspace")[0])
def Sh(theta, s):
    a=np.mod(theta,2*pi); a=np.where(a>pi,2*pi-a,a)
    cor=2+a*K(s/np.sqrt(np.maximum(a,1e-12)))
    return np.where(a<0.2, cor, Sval(a, s))
x=np.linspace(-5,5,801); wx=np.exp(-x*x/2); wx/=wx.sum()
W=np.outer(wx,wx)
def S1(t,c): return (wx*Sh(t*t*0.5*x,t*c)).sum()
def S2(t,c):
    a=Sh(t*t*0.5*x,t*c); return (W*np.minimum(a[:,None],a[None,:])).sum()
ts=np.linspace(0.05,5,496)
for c in (0.1,0.15,0.18,0.2,0.21,0.22,0.23,0.24,0.26,0.28,0.29,0.3,0.32):
    v1=np.array([S1(t,c) for t in ts]); v2=np.array([S2(t,c) for t in ts])
    print(f"c={c:.2f}: joint {v1.max():.4f} (t={ts[v1.argmax()]:.2f}) | two-halves sign-flip bound {v2.max():.4f} (t={ts[v2.argmax()]:.2f})")
