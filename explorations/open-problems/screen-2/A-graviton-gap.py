"""How far is the vacuum from the state that maximises S_gen at fixed volume?
Odd gravitons:  Q = K + 2pi*(g/2R) int phi^2 dr with g=+1.  Minimally coupled massless scalar: g=-1.
With r=R tanh(s/2):  Q/2pi = 1/2 int ds [pi^2 + phi_s^2 + (l(l+1)/sinh^2 s + g/(1+cosh s)) phi^2].
Gap per mode = S_rel(vacuum || e^-Q) = F(g)-F(0)-gF'(0), F = log Z at temperature 1/2pi.
Method 1: exact phase shifts.  Method 2: finite differences in a box."""
import mpmath as mp, numpy as np, scipy.linalg as sl
mp.mp.dps=25
arg=lambda z: mp.im(mp.loggamma(z))
def F(l,g):
    nu=-mp.mpf(1)/2+mp.sqrt((l+mp.mpf(1)/2)**2-2*g)
    dl=lambda w: arg(mp.mpc(.5,w))+arg(mp.mpc(l+1,w))-arg(mp.mpc((l+1-nu)/2,w))-arg(mp.mpc((l+2+nu)/2,w))
    return mp.quad(lambda w: dl(w)*2/(mp.expm1(2*mp.pi*w)),[1e-14,.05,.2,.5,1,2,4,7])
def gap(l,g=1):
    h=mp.mpf('1e-4'); return F(l,g)-g*(F(l,h)-F(l,-h))/(2*h)
def box(l,g=1,S=60.,n=6000):
    h=S/n; s=(np.arange(n)+.5)*h
    def eig(gg):
        d=np.full(n,2/h**2); d[0]=2/h**2; U=l*(l+1)/np.sinh(np.minimum(s,300))**2+gg/(1+np.cosh(s))
        return np.sqrt(sl.eigvalsh_tridiagonal(d+U,np.full(n-1,-1/h**2)))
    f=lambda gg: -np.log1p(-np.exp(-2*np.pi*eig(gg))).sum()
    return f(g)-f(0)-g*(f(1e-2)-f(-1e-2))/2e-2
if __name__=="__main__":
    print(" l   gap(g=+1)     box          l^2*gap   gap(g=-1)")
    tot=0
    for l in (2,3,4,6,8,12,16,24,32,64,128):
        a=gap(l); b=box(l) if l<=16 else float('nan'); print(l,mp.nstr(a,8),"%.6g"%b,mp.nstr(l*l*a,6),mp.nstr(gap(l,-1),6),flush=True)
    c=mp.quad(lambda w:-mp.im(mp.psi(1,mp.mpc(.5,w)))*2/mp.expm1(2*mp.pi*w),[1e-14,.05,.5,1,2,4,7])/8
    print("predicted limit of l^2*gap:",mp.nstr(c,8)," -> total gap grows as",mp.nstr(2*c,6),"* log(l_max)")
