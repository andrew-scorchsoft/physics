"""Numbers behind the l-uniform bounds in Theorems M3, D and E.  s = ball coordinate, r=R tanh(s/2), units of modular flow.
A=-d^2+l(l+1)/sinh^2 s, B=A+V, V=1/(1+cosh s), C=coth(pi a)/(2a), f_l(s)=f(s-ln 2l), f a unit bump on [0,1].
 b=l(Vf,Cf); squeezing gain (exact in the squeeze) times l^2; l*delta (thermal state of Q); l*[1-F(t)/F(0)] for Q's flow;
 the identity F(t)-F(0) = -2 int_0^t (V w,C u); Hilbert-Schmidt norms^2 of X-X*^-1 (finite: one l at a time is normal).
Finite differences in a box; about a minute."""
import numpy as np, scipy.linalg as sl
P=np.pi; S,n=40.,2400; h=S/n; s=(np.arange(n)+.5)*h; V=1/(1+np.cosh(s))
def spec(l,g):
    w2,U=sl.eigh_tridiagonal(np.full(n,2/h**2)+l*(l+1)/np.sinh(s)**2+g*V,np.full(n-1,-1/h**2)); return np.sqrt(w2),U
coth=lambda x:1/np.tanh(x)
print('  l     b    l*delta  l*flow(t=.1)/t^2  l*flow(t=.5)/t^2  identity err   gain*l^2     HS+      HS-')
tot=0; G=[]
for l in (2,4,8,16,32,64,128):
    a,U=spec(l,0); aB,UB=spec(l,1)
    y=s-np.log(2*l); f=np.where((y>0)&(y<1),np.sin(P*np.clip(y,0,1))**2,0); f/=np.sqrt((f*f).sum()*h)
    C=lambda v:U@(coth(P*a)/(2*a)*(U.T@v)); ip=lambda u,v:(u*v).sum()*h
    v=ip(f,C(f)); b=ip(V*f,C(f)); c=U.T@f; d=(c*c*a*coth(P*a)/2).sum()*h; cB=UB.T@f; e=(cB*cB*aB**2).sum()*h
    vQ=(cB*cB*coth(P*aB)/(2*aB)).sum()*h
    u=lambda t:UB@(np.cos(t*aB)*cB); w=lambda t:UB@(np.sin(t*aB)/aB*cB)
    F=lambda t:ip(u(t),C(u(t)))+((U.T@w(t))**2*a*coth(P*a)/2).sum()*h
    x,wt=np.polynomial.legendre.leggauss(12); t=.5; I=-2*sum(k*t/2*ip(V*w(t*(z+1)/2),C(u(t*(z+1)/2))) for z,k in zip(x,wt))
    eta=-np.geomspace(1e-5,.9,4000); gain=(-P*(((1+eta)**-2-1)*d+2*eta*d+2*eta*b+eta**2*e*v)).max(); G.append(gain*l*l)
    M=U.T@UB; hs=[]
    for g in (lambda z:coth(P*z/2)/(2*z),lambda z:np.tanh(P*z/2)/(2*z)):
        q=np.sqrt(g(a))[:,None]/np.sqrt(g(aB))[None,:]; hs.append(((M*(q-1/q))**2).sum())
    print('%4d %.4f  %.4f   %.4f            %.4f            %.1e     %.5f    %.2e  %.2e'%(l,l*b,l*(1-vQ/v),l*(1-F(.1)/v)/.01,l*(1-F(.5)/v)/.25,F(t)-v-I,gain*l*l,*hs),flush=True)
print('gain of the squeezed product state, one bump per mode, odd l=2..L grows as 2*%.4f*ln L nats'%G[-1])
