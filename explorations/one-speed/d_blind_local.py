"""How local is H=-log T?  (a) free field, exact kernel of E^2(p) for a MASSLESS field.
(b) interacting finite chain: isotropic Ising plus a field (non-integrable), Pauli
strings of log T sorted by range. (c) flow identity H'=g(ad_H)V, g(x)=(x/2)coth(x/2)."""
import numpy as np
from functools import reduce
N=48;q=2*np.pi*np.fft.fftfreq(N);w=2*(1-np.cos(q))
W=w[:,None,None]+w[None,:,None]+w[None,None,:]
E=np.arccosh(1+W/2);K1=np.fft.ifftn(E**2).real
f=np.where(E>0,E/np.sinh(np.where(E>0,E,1)),1);K2=np.fft.ifftn(f).real
print("(a) massless 3d free field, kernels along an axis; plain |p|-type kernel E for contrast")
KE=np.fft.ifftn(E).real
for r in (1,2,4,6,8,10,12): print(f"r={r:2} E^2:{K1[r,0,0]:+.2e} E/sinhE:{K2[r,0,0]:+.2e} E:{KE[r,0,0]:+.2e}")
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);I=np.eye(2)
def build(L,b,h):
    n=1<<L;z=np.array([1-2*((np.arange(n)>>(L-1-j))&1) for j in range(L)])
    V=-(b*(z[:-1]*z[1:]).sum(0)+h*z.sum(0));bs=-.5*np.log(np.tanh(b))
    KK=reduce(np.kron,[np.array([[np.cosh(bs),np.sinh(bs)],[np.sinh(bs),np.cosh(bs)]])]*L)
    return V,KK
def logT(L,b,h,s=1.):
    V,KK=build(L,b,h);d=np.exp(-s*V/2);T=d[:,None]*KK*d[None,:];e,U=np.linalg.eigh((T+T.T)/2)
    assert e.min()>0
    return -(U*np.log(e))@U.T,V,U,-np.log(e)
def pauli(H,L):                             # squared Pauli weights via fast transform
    n=1<<L;A=np.empty((n,n));i=np.arange(n)
    for x in range(n): A[x]=H[i,i^x]
    for j in range(L):
        A=A.reshape(n,1<<j,2,-1);A=np.stack([A[:,:,0]+A[:,:,1],A[:,:,0]-A[:,:,1]],2)
    return (A.reshape(n,n)/n)**2
print("(b) L=11 open chain: strength per site of all terms of range r")
L=11;i=np.arange(1<<L);sup=i[:,None]|i[None,:]
hb=np.zeros(1<<L,int);lb=hb.copy()
for v in range(1,1<<L): hb[v]=v.bit_length();lb[v]=(v&-v).bit_length()
R=np.where(sup>0,hb[sup]-lb[sup]+1,0)
for b,h in ((.30,.0),(.30,.10),(.4407,.0),(.4407,.10)):
    P=pauli(logT(L,b,h)[0],L);t=np.bincount(R.ravel(),P.ravel())
    print(f"b={b} h={h}: "+" ".join(f"{(t[r]/(L+1-r))**.5:.1e}" for r in range(1,L+1)))
L=7;d=1e-4;a=logT(L,.3,.1,1+d)[0];c=logT(L,.3,.1,1-d)[0];H,V,U,e=logT(L,.3,.1)
x=e[:,None]-e[None,:];g=np.where(abs(x)>1e-9,x/2/np.tanh(np.where(abs(x)>1e-9,x/2,1)),1)
print("(c) flow identity error",abs((a-c)/2/d-U@(g*(U.T@(V[:,None]*U)))@U.T).max())
