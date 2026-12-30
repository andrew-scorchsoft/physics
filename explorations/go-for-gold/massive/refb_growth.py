"""(a) refb_amp against the published leading high-energy table of 2609.10760 (their mPl^2 = 1/(2 x(1-x)), Q+^2=1/(x(1-x)), Q-/Q+ = 2x-1).
(b) does ANY of the 625 helicity amplitudes grow faster than s^2 at fixed t when beta1=beta3? contour coefficients N=3..6 of bigamp, and refb_amp at growing s."""
import numpy as np,refb_amp as R,arcs,itertools
if __name__=="__main__":
    x,b1,b2,b3=.3,.9,-.2,.5;n=b1+2*b2+b3;bm,bp=(b1-b3)/n,(b1+b3)/n;Qp=(x*(1-x))**-.5;Qm=(2*x-1)*Qp;mp=.5/(x*(1-x))
    s=4e3;t=-1.1e3;u=4-s-t;S=(s*t*u)**.5
    tab={(0,0,0,0):-Qp**2/144*(3+3*bm**2+2*Qm/Qp*bm-8*bp)*s*t*u/mp,
     (2,0,0,0):Qp*s*t*u*(bm*Qm-bp*Qp)/(24*6**.5*mp),
     (2,1,0,0):Qp*(s+2*t)*(2*bm*Qm-4*bp*Qp+bm**2*Qp)*S/(96*mp),
     (2,0,2,0):Qp*u*(4*u*(Qp-bm*Qm)-bm**2*Qp*t)/(48*mp),
     (2,0,1,0):-Qp*u*(4*Qp-4*bm*Qm+bm**2*Qp)*S/(96*mp),
     (2,-1,2,-1):bm**2*Qp**2*t*u*u/(48*s*mp),(2,2,2,2):s*(6*Qp**2*(1)-0*s)*0+s*(6*(Qp**2-3)*s*s-bm**2*Qp**2*t*u)/(12*t*u*mp)}
    v,_,_=R.amp(s,t,x,b1,b2,b3,list(tab));print("Ward %.0e"%R.WARD[0],"(a) ratio refb_amp / published:")
    for h,a in zip(tab,v): print("  ",h,"%.5f"%(a.real/tab[h]))
    ALL=arcs.ALL;print("(b) max over 625 helicities of |coefficient of s^N| at fixed t")
    for xx,bb in((.5,(.25,.25)),(.3,(-.4,.9)),(1.,(.6,-.1)),(.5,(.3,.1))):       # (beta2,beta3); beta1=1-2b2-b3
        a=np.max([abs(arcs.arcs(tt,xx,*bb,hel=ALL,Ns=(2,3,4,5,6),R=120.,n=16)).max(0) for tt in(-.8,-7.)],0);print("   x=%.1f beta_-=%.2f"%(xx,1-2*bb[0]-2*bb[1]),dict(zip((2,3,4,5,6),["%.1e"%q for q in a])))
    hel=[(0,0,0,0),(1,1,1,1),(1,0,1,0),(2,1,0,-1),(2,0,1,0),(1,1,0,0),(2,-1,1,-1),(1,0,0,0),(2,1,1,0),(2,0,0,0)];r=[abs(R.amp(s,-5.,.4,.3,.2,.3,hel)[0])/s**2 for s in(1e3,8e3)]
    print("   refb_amp, beta_-=0: |M|/s^2 at s=1000, 8000");[print("    ",h,"%.4f %.4f"%(a,b)) for h,a,b in zip(hel,*r)]
