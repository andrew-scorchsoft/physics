"""Kill test 3 (Q0871): vacuum, time-symmetric data  f(l)^2 dchi^2 + dl^2 + r(l)^2 dOmega.
Constraint is linear in f:  f'' + 2(r'/r)f' + (2r''/r - (1-r'^2)/r^2) f = 0,  f(0)=0, f'(0)=1.
Bubble area: A''/A = -2(1/r0^2 - 2 r''(0)/r0) in proper time. Take a negative-energy bubble that expands,
then flatten r'' in a small region at the bubble so it starts by shrinking, and see if E stays negative.
E is proportional to 2mu+b with r'^2 -> 1-2mu/r and f/f_inf -> 1+b/r."""
import numpy as np
from scipy.integrate import solve_ivp
def go(rpp,L=400.,r0=1.0):
    def rhs(l,y):
        r,p,f,g=y;q=rpp(l); return [p,q,g,-(2*p/r*g+(2*q/r-(1-p*p)/r**2)*f)]
    s=solve_ivp(rhs,[0,L],[r0,0,0,1],method='DOP853',rtol=1e-11,atol=1e-13,max_step=0.05 if L<50 else 0.2)
    r,p,f,g=s.y; mu=r[-1]*(1-p[-1]**2)/2
    fr=g[-1]/p[-1]; b=-fr*r[-1]**2/(f[-1]+fr*r[-1])
    return 2*mu+b,mu,b,(f[1:]>0).all(),(p>=-1e-12).all(),r,p
def fam(A,a,depth=0.,delta=0.):
    """r' rises through a hump above 1 then settles: r''=A sech^2-type pulse minus tail, compact support"""
    bump=lambda x:np.where(np.abs(x)<1,np.exp(1-1/np.maximum(1e-12,1-np.minimum(1,x*x))),0.)
    I=0.6034501  # half of ... normalised below numerically
    xs=np.linspace(-1,1,20001);I=np.trapezoid(bump(xs),xs)
    # target r'(inf)=1: two pulses
    def rpp(l):
        q=A*bump(l/a)-(A*a*I/2-1)/(I*a)*bump((l-a*C)/a)
        # the second bump restores r' after the dent, so r'(infinity)=1 still holds
        return q-depth*(bump(l/delta)-bump((l-2*delta)/(delta/2))) if delta else q
    return rpp
print("check: static bubble r''=1/(2r^2)")
s=None
import itertools
best=[]
for C in(2,3,5,8):
    for a in(0.3,0.6,1,2,3):
        for A in(0.3,.6,1,1.5,2,3,5):
            try:E,mu,b,ok,mono,r,p=go(fam(A,a),L=60)
            except Exception: continue
            if ok and mono: best.append((E,A,a,C))
best.sort()
good=[b for b in best if -200<b[0]<-0.5][:3]; print("negative-energy bubbles used:",good)
def shoot(rp,delta,L=60.,h=None):
    """second, independent method: fixed-step RK4"""
    n=int(L/h);y=np.array([1.,0,0,1]);dl=L/n
    def F(l,y):
        r,p,f,g=y;q=float(rp(l));return np.array([p,q,g,-(2*p/r*g+(2*q/r-(1-p*p)/r**2)*f)])
    for i in range(n):
        l=i*dl;k1=F(l,y);k2=F(l+dl/2,y+dl/2*k1);k3=F(l+dl/2,y+dl/2*k2);k4=F(l+dl,y+dl*k3);y=y+dl/6*(k1+2*k2+2*k3+k4)
    r,p,f,g=y;mu=r*(1-p*p)/2;fr=g/p;return 2*mu-fr*r*r/(f+fr*r)
for E0,A,a,C in good:
  for delta in(None,.1,.03,.01):
    rp=fam(A,a,*((A-0.25,delta) if delta else (0,0)))
    def segs():
        r0=[1.,0,0,1];l=0.;ok=True;mono=True
        for e in ([delta,1.5*delta,2.5*delta] if delta else [])+[60.]:
            def rhs(l,y):
                r,p,f,g=y;q=rp(l);return [p,q,g,-(2*p/r*g+(2*q/r-(1-p*p)/r**2)*f)]
            s=solve_ivp(rhs,[l,e],r0,method='DOP853',rtol=1e-11,atol=1e-13,max_step=(e-l)/40 if e<1 else .05)
            ok&=(s.y[2][1:]>0).all();mono&=(s.y[1]>=-1e-10).all();r0=list(s.y[:,-1]);l=e
        r,p,f,g=r0;mu=r*(1-p*p)/2;fr=g/p;return 2*mu-fr*r*r/(f+fr*r),p,ok,mono
    E,p,ok,mono=segs()
    chk=shoot(rp,delta,h=.005 if not delta else .0025) if delta in(None,.1,.03) else float('nan')
    print(f"A={A} a={a} C={C} dent={delta}: E={E:.4f} (RK4 {chk:.4f}) r'(inf)={p:.8f} f>0:{ok} r'>=0:{mono} r''(0)={float(rp(0.)):.3f} A''/A={-2*(1-2*float(rp(0.))):.2f}")
print("How wide can the shrinking region be? (r''(0)=0.25 or 0, so A''/A=-1 or -2)")
for E0,A,a,C in good:
  for q0 in(.25,0.):
    for delta in(.15,.2,.25,.3,.4):
      rp=fam(A,a,A-q0,delta);E,mu,b,ok,mono,r,p=go(rp,L=60.)
      if ok and mono and E<0: print(f"A={A} a={a} C={C} r''(0)={q0} dent={delta} E={E:.3f}")
