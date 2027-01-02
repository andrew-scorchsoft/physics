"""C_{k,2}(y) for SU(2), U(2): raw fixed-point sum (generic eps) + Gaussian quadrature (trapezoid)."""
import nek
from nek import *
mp.dps=40; nek.SGN=-1
def C2(k,y,su,red=False):
    y=mpf(y); s2=1/(4*mp.pi*y); N=2
    F=(lambda a: reduced(a,k,N)) if red else (lambda a: brute(a,k,mpf(10)**-11,N))
    # a = t/2*(1,1)+ (x,-x)/2 ; a_i indep var s2 -> t/2=mean var s2/2 ; difference var 2 s2
    h=mpf(1)/8*mp.sqrt(2*s2); n=72
    num=den=dis=mpf(0)
    s2D=s2*(mpf(3)/2 if su else 1)
    ts=[mpf(0)] if su else None
    for j in range(-n,n+1):
        x=(j+mpf(1)/2)*h if False else j*h+h/3
        g=mp.exp(-x*x/(4*s2))*x*x
        if su: tl=[(mpf(0),mpf(1))]
        else:
            # Gauss-Hermite exact in t (polynomial of degree<=4): 3 nodes
            r=mp.sqrt(3*s2/2); tl=[(-r,mpf(1)/6),(mpf(0),mpf(2)/3),(r,mpf(1)/6)]
        for t,wt in tl:
            a=[t+x/2,t-x/2]
            f=F(a); D=a[0]*a[1]+s2D
            num+=wt*g*(f[2]+s2D*f[0])*D; den+=wt*g*D*D; dis+=wt*g*f[0]
            if t is tl[0][0]: pass
    nrm=sum(mp.exp(-(j*h+h/3)**2/(4*s2))*(j*h+h/3)**2 for j in range(-n,n+1))
    return num/den-dis/nrm
if __name__=="__main__":
    import kernel
    from flint import arb,ctx
    ctx.prec=300
    for k in (1,2,3,4):
        for y in ('0.3','1'):
            for su in (True,False):
                print(k,y,'SU' if su else 'U', mp.nstr(C2(k,y,su),20), kernel.C(k,2,arb(y),su).real.str(20,radius=False),flush=True)
