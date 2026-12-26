"""Theorem 2 with R=3: only cycle types made of 1- and R-cycles matter. Their sum at large n, against the theorem's form."""
import numpy as np
from math import lgamma,log,pi
from two_layer import predV
def lw(m,R):
    p=np.arange(m%R,m+1,R); return p,np.array([-lgamma(x+1)-((m-x)//R)*log(R)-lgamma((m-x)//R+1) for x in p])
def restricted(n,b,R):
    z=np.exp(-2j*pi*b); l1=np.log(1+z); lR=np.log(1+z**R+0j); T=[]
    J=int(6*np.sqrt(log(n)))+3*R+20
    for m in range(max(1,n//2-J),min(n-1,n//2+J)+1):
        k=n-m; p,a=lw(m,R); q,c=lw(k,R); P=p<8*m**(1/R)+60; Q=q<8*k**(1/R)+60; p,a,q,c=p[P],a[P],q[Q],c[Q]
        E=np.outer(p,q)*l1+(m*k-np.outer(p,q))/R*lR+a[:,None]+c[None,:]; M=E.real.max(); T.append((M,np.exp(E-M).sum()))
    M=max(t[0] for t in T); return M,sum(t[1]*np.exp(t[0]-M) for t in T)
for b,R in ((0.36,3),(0.345,3),(0.63,3),(0.40,2)):
    for n in (50,51,52,53,200,201,1000,1001,1002):
        M,t=restricted(n,b,R); r,Mp,tp=predV(n,b)
        print("beta/pi %.3f R=%d n=%d ratio %.4f arg %.4f   log|V|/n^2=%.4f (limit %.4f)"%(b,r,n,abs(t/tp)*np.exp(M-Mp),np.angle(t/tp*np.exp(0j)),(M+log(abs(t)))/n**2,log(abs(2*np.cos(R*b*pi)))/R/4))
def pred_window(n,b,R):   # theorem's form, layer sizes near n/2 only
    lR=np.log(1+np.exp(-2j*pi*b*R))/R; J=int(6*np.sqrt(log(n)))+3*R+20; T=[]
    for m in range(n//2-J,n//2+J+1):
        if m%R==0:
            p,a=lw(n-m,R); s=p<8*n**(1/R)+60; M=a[s].max()
            T.append(lR*m*(n-m)-(m//R)*log(R)-lgamma(m//R+1)+M+log(np.exp(a[s]-M).sum()))
    T=np.array(T); M=T.real.max(); return M,2*np.exp(T-M).sum()
print("large n")
for b,R in ((0.36,3),(0.345,3),(0.63,3)):
    for n in (1001,20000,20001,20002,100000,100001):
        M,t=restricted(n,b,R); Mp,tp=pred_window(n,b,R); q=t/tp*np.exp(M-Mp)
        print("beta/pi %.3f n=%d ratio-1 = %.2e"%(b,n,abs(q-1)))
