"""Does the thermal state of Q live in the vacuum's Hilbert space?  Odd gravitons, one radial wave per (l,m).
r=R tanh(s/2).  Vacuum: H=pi int(p^2+phi A phi), A=-d_s^2+l(l+1)/sinh^2 s.   Q: A -> A+g/(1+cosh s), g=+1 (minimal scalar: g=-1).
1. Kakutani test on the commuting variables phi(f_l), f_l=exp(-(s-log 2l)^2).  delta_l = 1-Var_Q/Var_vac.  Singular if sum (2l+1)delta_l^2 diverges.
2. The same after letting the vacuum flow for modular time t=1 under Q: is Q's flow implementable?
3. S_rel(vac||e^-Q) per mode, 2nd order in g, with log Z=-sum log 2sinh(pi w), and with the zero-point part dropped (as in A-graviton-gap.py).
Box of length S, n points; a few minutes."""
import numpy as np, scipy.linalg as sl
P=np.pi
def modes(l,g,S,n):
    h=S/n; s=(np.arange(n)+.5)*h; W=1/(1+np.cosh(s))
    w2,U=sl.eigh_tridiagonal(np.full(n,2/h**2)+l*(l+1)/np.sinh(np.minimum(s,300))**2+g*W,np.full(n-1,-1/h**2))
    return s,h,np.sqrt(w2),U,W
def second(w,V,h,dh):
    a=w[:,None];b=w[None,:]
    with np.errstate(all='ignore'): d=(h(a)-h(b))/(a*a-b*b)
    i=np.arange(len(w)); d[i,i]=dh(w)/(2*w); return .5*(V*V*d).sum()
e=lambda x:np.expm1(np.minimum(2*P*x,600))
full=(lambda x:-P/np.tanh(P*x)/(2*x),lambda x:P/2*(P/np.sinh(np.minimum(P*x,300))**2/x+1/np.tanh(P*x)/x**2))
drop=(lambda x:-P/x/e(x),lambda x:P/x**2/e(x)+2*P*P/x*np.exp(np.minimum(2*P*x,300))/e(np.minimum(x,300/(2*P)))**2)
print('  l  l*delta(g=+1) l*delta(g=-1) l*delta(flow)  l^2*S_rel  l^2*S_rel(zero-point dropped)')
tab={}
for l in (2,4,8,16,32,64,128):
    S,n=60.,2500
    s,h,w,U,W=modes(l,0,S,n); f=np.exp(-(s-np.log(2*l))**2); c=U.T@f; v=(c*c*.5/w/np.tanh(P*w)).sum(); out=[]
    for g in (1,-1):
        _,_,wg,Ug,_=modes(l,g,S,n); cg=Ug.T@f; out.append(l*(1-(cg*cg*.5/wg/np.tanh(P*wg)).sum()/v))
        if g==1:
            C=lambda x,k: (U.T@x)**2@(.5*w**k/np.tanh(P*w)); x=Ug@(np.cos(wg)*cg); y=Ug@(np.sin(wg)/wg*cg); fl=l*(1-(C(x,-1.)+C(y,1.))/v)
    V=(U.T*W)@U; a,b=l*l*second(w,V,*full),l*l*second(w,V,*drop); tab[l]=a
    print('%4d  %.4f  %.4f  %.4f  %.4f  %.4f'%(l,out[0],out[1],fl,a,b),flush=True)
L=np.arange(2,201); g=np.interp(np.log(L),np.log(list(tab)),list(tab.values()))
print('sum over odd modes l=2..200 of S_rel(vac||e^-Q), nats:',((2*L+1)*g/L**2).sum())
