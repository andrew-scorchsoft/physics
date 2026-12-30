"""Numbers at special points; trace-Einstein check; Martin-Reall comparison; singlet scan."""
from sub import *
import kk, singlet as sg, mpmath as mp
print('---- extras')
P28=kk.SH+kk.S3
def ephi(a,b):
    """residual of the (mu nu) trace equation box5 phi+lap phi=(phi F^2+dF^2)/72 on ker C"""
    M,C,K,L2=mats(a,b);g,Gam=kk.geom(a);F=kk.background(a,b);gi=1/g
    N=sl.null_space(C,rcond=1e-9);r=0
    for v in N.T:
        mv=M@v
        H=sum(c*h for c,h in zip(v[:12],kk.SH));A=sum(c*h for c,h in zip(v[12:],kk.S3));H2=sum(c*h for c,h in zip(mv[:12],kk.SH))
        tr=lambda X:np.einsum('mm...,m->...',X,gi);phi=-tr(H)/3
        lap=np.einsum('mm...,m->...',kk.cov(kk.cov(phi,Gam),Gam),gi)
        f4=kk.alt4(kk.cov(A,Gam));Fu=np.einsum('mpqr,m,p,q,r->mpqr',F,gi,gi,gi,gi)
        F2=(F*Fu).sum();FFu=np.einsum('mpqr,npqr,n->mn',F,Fu,1/gi**0*np.ones(6))
        dF2=2*np.einsum('mpqr...,mpqr->...',f4,Fu)-4*np.einsum('mpqr,npqr,mn...,n->...',Fu,np.einsum('npqr,p,q,r->npqr',F,np.ones(6),np.ones(6),np.ones(6)),H,gi)
        r=max(r,np.abs(-tr(H2)/3+lap-(phi*F2+dF2)/72).max())
    return r
a=roots(50);print('E_phi residual',ephi(a,fluxes(a)))
w=[low(roots(68),fluxes(roots(68)),i,20) for i in (minus,plus)];print('KE odd',w[0],'\nKE even',w[1])
s=np.sqrt(33);f=lambda l,sg_:2*(l+2+sg_*np.sqrt(16*l+4));print('Martin-Reall lambda/c^2=9-+sqrt33, 8:',[f(l,e) for l in (9-s,9+s,8) for e in (-1,1)])
for n,(s1,s2) in {'p1':(2.87736498,6.65331412),'p2':(3.55091105,6.34567958),'(4,4)':(4,4),'(2,2)':(2,2)}.items():
    a=np.array([1/s1,1/s2,1.]);y=(a[0]*a[1]+a[1]*a[2]+a[0]*a[2])/a.sum()**2;z=a.prod()/a.sum()**3
    # solve m from y(m)
    c=[mm for mm in np.roots([1-3*y,-4,103-384*y]).real if abs((mm-14)*(7*mm*mm-88*mm+346)/(162*(mm-8)*(mm*mm+128))-z)<1e-7]
    b=fluxes(a);print(n,'m=',c,'R1=',(a[0]**2-a[1]**2-a[2]**2+6*a[1]*a[2])/a.prod(),'lowest in 8:',low(a,b,minus,2),'singlets',sg.ns['spectrum'](a,b)[0])
for lo,hi in ((2,6.8644712),(29.1355288,68)):
    v=[(sg.ns['spectrum'](roots(m),fluxes(roots(m)))[0][0],m) for m in np.linspace(lo,hi,300)]
    print('singlet lowest: min',min(v),'max',max(v));bad=[m for q,m in v if q<-4];print('  below -4 for m in',(min(bad),max(bad)) if bad else None)
g=[roots(m).min() for m in np.linspace(2,6.8644712,2000)];print('min a_i/e1 boomerang',min(g))
print('beta=0 on boomerang at m=',[r.real for r in np.roots([37,-42,1776,-13184]) if abs(r.imag)<1e-9]); 
