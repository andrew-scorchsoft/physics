"""Overlap of the vacuum with the e^-Q state, per angular mode (odd gravitons). If l^2 * (-log overlap) tends to a constant,
the product over all (2l+1) modes per l is zero: the two states cannot live in the same Hilbert space."""
import numpy as np, scipy.linalg as sl
def G(l,g,S,n):
    h=S/n;s=(np.arange(n)+.5)*h;d=2/h**2+l*(l+1)/np.sinh(s)**2+g/(1+np.cosh(s))
    w2,V=sl.eigh_tridiagonal(d,np.full(n-1,-1/h**2));w=np.sqrt(w2)
    return (V*(w*np.tanh(np.pi*w/2)))@V.T,(V*(w/np.tanh(np.pi*w/2)))@V.T,np.log(w*np.tanh(np.pi*w/2)).sum(),np.log(w/np.tanh(np.pi*w/2)).sum()
for l in (2,4,8,16,32):
    a=G(l,0,30,1500);b=G(l,1,30,1500);t=0
    for i in (0,1): t+=.5*np.linalg.slogdet((a[i]+b[i])/2)[1]-.25*(a[2+i]+b[2+i])
    print(l,"-log overlap",t,"l^2 x",l*l*t)
