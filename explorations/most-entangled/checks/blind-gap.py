# Written AFTER the comparison. Relative entropy S_rel(vacuum || e^-Q/Z) per magnetic mode, with and without the zero-point energy
# of Q.  S_rel = <Q-K>_vac + log Tr e^-Q - log Tr e^-K, so log Tr e^-Q = -sum log(2 sinh(pi w)), zero point included.
# (1) one oscillator, where S_rel can also be got directly from the Gaussian states; (2) exact phase shifts (dl as in A-graviton-gap.py).
import mpmath as mp
mp.mp.dps=40
print('one oscillator, K=2pi*(p^2+x^2)/2, Q=K+2pi*g x^2/2')
for g in (mp.mpf(1)/2,mp.mpf(1)):
    w=mp.sqrt(1+g); xx=mp.coth(mp.pi)/2; nu0=mp.coth(mp.pi)/2; nu1=mp.coth(mp.pi*w)/2
    # direct: -S(vac) - <log rho_Q>, by summing over the number basis: rho_Q=(1-q)q^n, n=(p^2+w^2 x^2)/(2w)-1/2
    S0=(nu0+.5)*mp.log(nu0+.5)-(nu0-.5)*mp.log(nu0-.5); q=mp.exp(-2*mp.pi*w); n=(xx+w*w*xx)/(2*w)-.5
    direct=-S0-(mp.log(1-q)+n*mp.log(q))
    A=mp.pi*g*xx; full=A+mp.log(mp.sinh(mp.pi)/mp.sinh(mp.pi*w))
    f=lambda g: -mp.log(1-mp.exp(-2*mp.pi*mp.sqrt(1+g)))
    print('  g=%s direct %s | with zero point %s | without %s'%(mp.nstr(g,3),mp.nstr(direct,10),mp.nstr(full,10),mp.nstr(f(g)-f(0)-g*mp.diff(f,0),10)))
arg=lambda z: mp.im(mp.loggamma(z))
def dl(l,g,w):
    nu=-mp.mpf(1)/2+mp.sqrt((l+mp.mpf(1)/2)**2-2*g)
    return arg(mp.mpc(.5,w))+arg(mp.mpc(l+1,w))-arg(mp.mpc((l+1-nu)/2,w))-arg(mp.mpc((l+2+nu)/2,w))
def gap(l,zero):
    h=mp.mpf('1e-6')
    f=lambda w: (dl(l,1,w)-(dl(l,h,w)-dl(l,-h,w))/(2*h))*(2/mp.expm1(2*mp.pi*w)+zero)
    pts=[mp.mpf('1e-12'),.05,.2,.5,1,2,4,7]+([l+8,4*l+30,40*l+300,400*l+3000] if zero else [])
    return mp.quad(f,pts)
if __name__=='__main__':
    print(' l   without zero point   with zero point   l^2 x (with)'); last=None
    for l in (2,3,4,8,16,32,64,128,256):
        a,b=gap(l,0),gap(l,1); print('%4d  %s  %s  %s'%(l,mp.nstr(a,7),mp.nstr(b,7),mp.nstr(l*l*b,6)),'' if last is None else 'slope of l^2*gap against log l: %s'%mp.nstr((l*l*b-last[1])/mp.log(mp.mpf(l)/last[0]),5),flush=True); last=(l,l*l*b)
