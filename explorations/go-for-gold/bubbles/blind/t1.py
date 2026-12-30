# conventions and curl omega checks
import numpy as np, sympy as S
from core import *
u,q,p,v,U,Q,P,V=S.symbols('u q p v U Q P V')
def A(u,q,p,v): return dict([((i,j,k),[u,q,-p,-v][i+j+k]) for i in(0,1) for j in(0,1) for k in(0,1)])
def TT(a,b): return S.Matrix(2,2,lambda i,j:a[i,0,0]*b[j,1,1]+a[i,1,1]*b[j,0,0]-a[i,0,1]*b[j,1,0]-a[i,1,0]*b[j,0,1])
a=A(u,q,p,v);b=A(U,Q,P,V)
print('D(4.10)-det T =',S.expand(3*p**2*q**2+4*p**3*u+4*q**3*v+6*u*q*p*v-u**2*v**2-TT(a,a).det()))
s=TT(a,b); s=S.expand(s[0,1]-s[1,0]); print('T12-T21=',s,'; |<(4,0,1,0),(0,1,0,4)>|=',abs(s.subs(dict(zip((u,q,p,v,U,Q,P,V),(4,0,1,0,0,1,0,4))))),'(paper: 19), D=',[S.expand(3*p**2*q**2+4*p**3*u+4*q**3*v+6*u*q*p*v-u**2*v**2).subs(dict(zip((u,q,p,v),z))) for z in((4,0,1,0),(0,1,0,4),(4,1,1,4))])
rng=np.random.default_rng(1); mx=0;md=0
for tr in range(50):
    n=rng.integers(2,5); G=rng.normal(size=(n,2,4)); X=rng.normal(size=(n,3)); 
    # solve h
    L=np.array([[sp(e.reshape(2,4),G[a]) for e in np.eye(8)] for a in range(n)])
    rhs=bubble(np.zeros((2,4)),G,X); h=(np.linalg.lstsq(L,rhs,rcond=None)[0]+0).reshape(2,4)
    assert abs(bubble(h,G,X)).max()<1e-9
    x=rng.normal(size=(1,3))*1.5; e=1e-4
    J=np.array([(omega(x+e*d,G,X)-omega(x-e*d,G,X))[0]/(2*e) for d in np.eye(3)])
    dH=np.array([(Hx(x+e*d,h,G,X)-Hx(x-e*d,h,G,X))[0]/(2*e) for d in np.eye(3)])
    curl=np.array([J[1,2]-J[2,1],J[2,0]-J[0,2],J[0,1]-J[1,0]]); src=sp(dH,Hx(x,h,G,X))
    mx=max(mx,abs(curl-src).max()/abs(src).max()); md=max(md,abs(np.trace(J))/abs(src).max())
print('max rel err curl w - <dH,H>:',mx,' div:',md)
# compare with Bates-Denef (4.21)
l=.7;X=np.array([[0,0,-l],[0,0,l]]);G=rng.normal(size=(2,2,4));k=sp(G[0],G[1])
for x in rng.normal(size=(3,3)):
    r=np.linalg.norm(x);ct=x[2]/r;c1=(x[2]+l)/np.linalg.norm(x-X[0]);c2=(x[2]-l)/np.linalg.norm(x-X[1])
    wphi=k/2/l*((l*l-r*r)/np.sqrt(l**4+r**4-2*l*l*r*r*(2*ct**2-1))+1-c1+c2)
    w=omega(x[None],G,X)[0]; print('B-D 4.21',wphi,'mine',x[0]*w[1]-x[1]*w[0])
