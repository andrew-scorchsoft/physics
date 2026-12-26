import numpy as np
from prof import fun
from fk import BG,GR
def test(F,l0):
    b=BG(F,l0,80001);l=np.array([-4.,-2.,-1.,-.5,-.2,-.05]);h=1e-4
    def Y(l):
        u,w,J,c,P1,lz,V,M,k1=b.coef(l);s=np.exp(l+b.logq(l));s=s/np.exp(b.logq(0.));s1=(1+u)*s
        u1=F(l)[1];P2=u1/np.sqrt(u)
        al=-s*(J+2)/2;ch=-s;at=-c*w*s;p=s*P1;p1=s1*P1+s*P2
        # pi from flux: at'=cw(pi+2ch+lz p);  at'=-(cw s)'
        w1=F(l)[4];atp=-(c*w*s1+c*w1*s-c*w*w*s);pi=atp/(c*w)-2*ch-lz*p
        return np.stack([al,ch,at,pi,p,p1],-1)
    d=(Y(l-2*h)-8*Y(l-h)+8*Y(l+h)-Y(l+2*h))/(12*h);b.raw=True;A0,_=b.mats(l);r=d-np.einsum('nij,nj->ni',A0,Y(l))
    print(np.array2string(r/np.abs(Y(l)).max(1)[:,None],precision=2,max_line_width=150));print('pi',Y(l)[:,3])
kw=dict(um=0.79698,l1=-5.29513,D=1.61983,wd=.68835,tail=.3440,frac=.60668,lq=-1.8525,p=4.19078,l2=.03023)
test(GR(1.),-9.);test(fun(1.3569,**kw),-9.)
