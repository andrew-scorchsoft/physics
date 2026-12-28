"""Outgoing characteristics x(a)=1/r, a compact label; Chebyshev quadratures
on a in [0,1]. Before switch use W=(U+J)/d**1.5, s=v/d. After switch
remesh on [0,x_h] each unit time. Outputs energies outside marginal sphere."""
import numpy as np
from numpy.polynomial.chebyshev import chebvander,chebint,chebder
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from math import exp, cos, pi
def bump(t):
    z=(t-.5)/.4
    if abs(z)>=1: return 0.,0.
    h=1/(1-z*z)
    b=exp(1-h)
    g=-5*z*h*h
    return b*g,b*(g*g-12.5*h*h-50*z*z*h**3)
A=(.2/quad(lambda s:bump(s)[1]**2,.1,.9,epsrel=1.e-13,points=[.15,.2,.5,.8,.85])[0])**.5
def trial(d,n,eng=True,tend=15,tol=3e-13):
    a=.5*(1-np.cos(np.pi*np.arange(n+1)/n))
    def vand(a):return chebvander(2*a-1,n)
    V=vand(a); inv=np.linalg.inv(V)
    D=2*V[:,:-1]@chebder(inv)
    Q=.5*chebvander(2*a-1,n+1)@chebint(inv,lbnd=-1)
    Q[0,:]=0.
    def metric(x,I,dens):
        if not eng: return 1.,.5,.5*(1-x)
        N=np.exp(-.5*(Q@(x*dens)))
        B=(.5+I)-.25*(Q@(N*dens))
        return N,B,N*.5-x*B
    def ode(t,y,pre):
        I=y[-1]
        x,W=y[:-1].reshape(2,n+1)
        J,f=bump(t) if pre else (0.,0.)
        S=d*W-A*J
        jac=D@x
        N,B,c=metric(x,I,d*S*S*jac)
        slope=x*(c-x*B)*S-Q@(c*jac*S)
        return np.r_[-(d if pre else 1.)*x*x*c,slope if pre else slope/d,.5*(A*f)**2]
    def march(y,pre):
        out=solve_ivp(ode,[0.,1.],y,args=(pre,),method="DOP853",
                rtol=tol,atol=tol*(1.e-5 if pre else 1.e-7),max_step=.007 if pre else .2)
        assert out.success
        I=out.y[-1,-1]
        x,W=out.y[:-1,-1].reshape(2,n+1)
        N,B,c=metric(x,I,d**3*W**2*(D@x))
        # Compute the marginal root and invert ray position by Newton.
        def at(v,b):return np.polynomial.chebyshev.chebval(2*b-1,inv@v)
        end=brentq(lambda u:at(c,u),0.,1.,xtol=1e-15) if at(c,1.)<0. else 1.
        xh=at(x,end)
        xn=xh*a
        b=end*a
        for _ in range(6):b-=(at(x,b)-xn)/at(D@x,b)
        Wn=at(W,b)
        assert np.max(abs(at(x,b)-xn))<1e-10
        N,B,c=metric(xn,I,d**3*xh*Wn**2)
        residual=xh*d**3*.5*(Q[-1]@(c/N*Wn**2))
        return np.r_[xn,Wn,I],residual
    y,res=march(np.r_[a,np.zeros(n+2)],True)
    ans=[res]
    for _ in range(tend):
        y,res=march(y,False)
        ans.append(res)
    return np.array(ans)
if __name__=='__main__':
    print('A', A)
    print('d     n   test(d) test(d+8) coupled(d) coupled(d+8)')
    for d in [.1,.01,.001,.03,.003,.0003]:
        for n,tol in [(32,1.e-11),(64,3.e-13),(96,1.e-13)]:
            vals=[]
            for coupled in [False,True]:
                e=trial(d,n,coupled,tend=8,tol=tol)
                vals.extend([e[0],e[-1]])
            print('%.3g %d'% (d,n),*['%.12e'%f for f in vals],flush=True)
