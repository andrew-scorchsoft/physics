"""Can a different vector xi repair the fixed-V3 operator?  Odd gravitons, r=R tanh(s/2), one radial wave per l.
H = (1/2) int (1+b(s)) [pi^2 + phi'^2 + l(l+1)phi^2/sinh^2 s] + g phi^2/(1+cosh s)/... with g=1 for 'hold V3', g=0 for 'hold V4',
b = xi/xi_conformal - 1 = c exp(-p s), i.e. b ~ (distance to edge)^p.  Smearing f(s-log 2l), which sits at distance ~R/l.
d_phi, d_pi = relative change of the variances of phi(f), pi(f) against the vacuum.  A state in the vacuum's Hilbert space
needs sum (2l+1) d^2 finite, so l*d must tend to 0."""
import numpy as np, scipy.linalg as sl
S,n=30.,1200; h=S/n; s=(np.arange(n)+.5)*h
def var(l,g,c,p,y0=0.):
    b=1+c*np.exp(-p*s); sh=np.sinh(s); bm=1+c*np.exp(-p*(s[:-1]+h/2)); e=np.zeros(n+1); e[1:-1]=bm; e[0]=1+c; e[-1]=1
    dg=(e[:-1]+e[1:])/h**2+b*l*(l+1)/sh**2+g/(1+np.cosh(s)); od=-e[1:-1]/h**2
    q=np.sqrt(b); w2,U=sl.eigh_tridiagonal(dg*b,od*q[:-1]*q[1:]); w=np.sqrt(w2); C=1/np.tanh(np.pi*w)
    f=np.exp(-(s-np.log(2*l)-y0)**2); x=U.T@(q*f); y=U.T@(f/q)
    return (x*x*C/2/w).sum(),(y*y*C*w/2).sum()
print('columns: l, then l*d_phi, l*d_pi for each case')
cases=[('V3, xi conformal',1,0,1)]+[('V4, b=e^-ps, p=%s'%p,0,1.,p) for p in (.5,1,1.5,2)]
Ls=(8,16,32,64,128); tab={}
for l in Ls: tab[l,'v']=var(l,0,0,1)
for nm,g,c,p in cases:
    print('%-26s'%nm,'  '.join('%d: %+.3f %+.3f'%((l,)+tuple(l*(a/v-1) for a,v in zip(var(l,g,c,p),tab[l,'v']))) for l in Ls),flush=True)
# Could b=c e^-s cancel the V3 term?  Only if the responses of all observables to the two terms were proportional.
print('l*(d_phi, d_pi) for four positions y0 of the smearing (f centred at log 2l + y0): V3 term, then b=e^-s, linear response; ratio')
def lin(l,g,c,y0):
    a=var(l,g*.01,c*.01,1,y0); v=var(l,0,0,1,y0); return [l*100*(x/z-1) for x,z in zip(a,v)]
for l in (64,128):
    for y0 in (-1.5,0,1.5,3):
        A,B=lin(l,1,0,y0),lin(l,0,1,y0); print('l=%d y0=%+.1f  V3 %+.4f %+.4f   b %+.4f %+.4f   ratios %.3f %.3f'%(l,y0,*A,*B,A[0]/B[0],A[1]/B[1]),flush=True)
