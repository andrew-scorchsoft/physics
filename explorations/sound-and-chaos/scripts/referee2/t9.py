from core import *
def cosh(n,s,g):
    d=n+1;B=(-s*(d-s)+n*d*g*g)/2
    return (lambda f:-n*d*np.cosh(g*f)+B*f*f,lambda f:-n*d*g*np.sinh(g*f)+2*B*f,lambda f:-n*d*g*g*np.cosh(g*f)+2*B)
# n=2,s=1: phi=al b+be b^2; Ward identity eps-nP = (d-s)... check alpha*beta relative to C
for ph in (.5,1.5,3):
    P=cosh(2,1,.8);S=sol(*P,2,ph,9.);o=obs(P[0],2,ph,S);c=np.exp(S.y[2,-1]);a,b=coef(2,1,S.t[-1],S.y[0,-1],S.y[1,-1]);C=c*(-P[0](ph)/2)
    cs,_=cs2(*P,2,1,ph,9.);vB2=o['delta']/4
    # A eps*(d/n): from first law by integrating is C - k*al*be ; report ratio (d-2s) s al be /C
    print('n=2 ph',ph,'source*vev/(eps+P)=%.4f'%(a*b/C),'cs2 %.4f vB2 %.4f step5 rhs %.4f'%(cs,vB2,.75*np.exp(2-3/(1+cs))))
