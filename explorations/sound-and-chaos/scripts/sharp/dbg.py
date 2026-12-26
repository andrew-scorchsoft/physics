from probe import sample,build
import numpy as np
from adversary import *
from scipy.linalg import eigh_tridiagonal
rng=np.random.default_rng(1)
for i in range(6000):
    P=sample(rng);n=P[0]
    if (n-1)*(P[3]-1)/(n+1)>=1:continue
    s=build(P,1200)
    if (n-1)*(s[3][0]-1)/(n+1)>=1:continue
    if lowest(*s)==0 and s[6][-1]<.5*bound(n,s[3][0]):break
n,l,u,c,w,x,R=s;k=n-1;m=lambda y:(y[1:]+y[:-1])/2;S=c*(k+u+w);h=np.diff(l)
A=m(S);f=1-m(x);kp=2*m(u)*m(c)*f/m(R)/h
dd=np.r_[k*c[0]-A[0],A[:-1]-A[1:],A[-1]-S[-1]];dd[:-1]+=kp;dd[1:]+=kp
print(dd[:5],kp[:5],dd[-3:],kp[-3:],len(dd),len(kp),kp.min())
print(eigh_tridiagonal(dd,-kp,select='i',select_range=(0,2))[0])
p=dd[0];ps=[p]
for a,b in zip(dd[1:],kp):p=a-b*b/p;ps.append(p)
ps=np.array(ps);print((ps<0).sum(),ps.min(),ps[-3:], 'kc0-A0',k*c[0]-A[0], 'w0',w[:3],'c0',c[:3])
