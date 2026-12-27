"""Manuscript trial-profile table (numerics.tex) recomputed with the convolution kernel."""
import numpy as np
from g27_linear_norm import kernel_table,k2fun
from scipy.optimize import brentq
K2=k2fun(kernel_table(N=300,beta=10.,rtol=1e-9)); k0=brentq(lambda k:np.sin(k)-k*np.cos(k),4,4.7)
def val(d,N):
    h=d/N; j=np.arange(N); c=np.where(j>0,K2(np.abs(j-1)*h),0.); T=(K2((j+1)*h)-2*K2(j*h)+c)/h; T[0]=K2(np.array([h]))[0]/h+1
    F=np.fft.rfft(T,2*N); K=lambda z:np.fft.irfft(F*np.fft.rfft(z,2*N),2*N)[:N]
    t=np.arange(N+1)/N; a=np.diff(np.sin(np.pi*t/2)); b=np.diff(np.cos(k0*(1-t))); A,B=K(a),K(b); c=B.sum()/A.sum()
    return d*d*np.array([(a@a)/(A@A),((b-c*a)@(b-c*a))/((B-c*A)@(B-c*A))])
for d in (10,100,1000,10000):
    x,y=val(d,1<<13),val(d,1<<14); print(d,(4*y-x)/3)
