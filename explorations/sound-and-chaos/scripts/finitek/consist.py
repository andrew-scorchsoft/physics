"""unused yy-equation at k!=0 for arbitrary data: tests every k-dependent term through integrability"""
import numpy as np
from reg import fun
from fk import BG
b=BG(fun(h=1.4,xi=1.,um=.95,l1=-4.,l2=-.3,wd=.3,tail=.1,lq=-4.,m=1.5),-11.);b.raw=True
l=np.array([-5.,-3.,-1.,-.4,-.1]);rng=np.random.default_rng(0);Y=rng.normal(size=(5,6));h=1e-4
for k in(0.,3.,50.,400.):
    M=lambda x:(lambda a:a[0]+k*k*a[1])(b.mats(x));A=M(l);dA=(M(l-2*h)-8*M(l-h)+8*M(l+h)-M(l+2*h))/(12*h)
    mv=lambda A,y:np.einsum('nij,nj->ni',A,y);Y1=mv(A,Y);Y2=mv(dA,Y)+mv(A,Y1)
    u,w,J,c,P1,lz,V,_,k1=b.coef(l);K=k*k*k1;a,ch,at,pi,p,pp=Y.T;a1,ch1,at1=Y1.T[:3];ch2=Y2[:,1]
    t=[-8*(-3+u-J-w*J/4)*ch,-2*(V+lz*w*J/2)*p,-2*w*J*ch,2*J*at1/c,-lz*w*J*p,4*K*ch,(-24+8*u-8*J)*(a+ch),8*a1+(20-4*u+4*J)*ch1,-4*ch2]
    print(k,'relative residual',np.abs(sum(t))/np.max(np.abs(t),0),'kappa^2',K)
