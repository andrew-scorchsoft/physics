import numpy as np
lams=np.array([0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0,1.2,1.5,2.0])
Kv=np.array([1.284,0.5835,0.326,0.1631,0.0325,-0.0873,-0.2069,-0.3326,-0.4683,-0.7775,-1.144,-1.8089,-3.2338])
def K(l): return np.where(l<=2, np.interp(l,lams,Kv), -0.8085*l*l)
x=np.linspace(1e-6,6,60001); w=np.exp(-x*x/2); w/=w.sum()   # |h| = 0.5 x (half-normal, sd 1/2)
def I1(c):
    h=0.5*x; return (w*h*K(c/np.sqrt(h))).sum()
xs=np.linspace(1e-6,6,1201); ws=np.exp(-xs**2/2); ws/=ws.sum()
def I2(c):
    h=0.5*xs; v=h*K(c/np.sqrt(h)); return (np.outer(ws,ws)*np.minimum(v[:,None],v[None,:])).sum()
for c in (0.2,0.25,0.28,0.3,0.32,0.34,0.36,0.38,0.4,0.45,0.5):
    print(f"c={c}: joint-control corner coefficient {I1(c):+.5f}; two-halves sign-flip {I2(c):+.5f}")
