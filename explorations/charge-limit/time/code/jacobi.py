# second, separate check of the crossing: linear focusing equation for rays next to the axis, integrated in Z (no Hamiltonian ray tracing)
from rays import *
from scipy.interpolate import CubicSpline
for f in sys.argv[1:]:
    s=Opt(f); Z=np.exp(np.linspace(np.log(.02),np.log(12),6001))
    def cov(r):
        R=np.hypot(r,Z); th=np.arctan2(r,Z); x=np.clip(np.log(R),s.x0,s.x1); q0,q1,q2,q3=[p.ev(x,th) for p in s.sp]; S,C=np.sin(th),np.cos(th); a,b,m=q1/q0,q2/q0,q3*S/q0
        return a*C*C+b*S*S-2*m*S*C, a*S*S+b*C*C+2*m*S*C, a*S*C-b*S*C+m*(C*C-S*S)
    out=[]
    for e in(2e-3,4e-3):
        r=e*Z; zz0,rr0,_=cov(0*Z); zz,_,rz=cov(r); a=np.sqrt(zz0); kap=(zz/zz0-1)/r**2; m=rz/r; ma=CubicSpline(Z,m/a); P=CubicSpline(Z,rr0/a); W=CubicSpline(Z,a*kap-ma(Z,1))
        for c in(0.,1.,1e6):
            y0=[1.,P(Z[0])/(Z[0]+c)] ; ev=lambda z,y:y[0]; ev.terminal=True; k=solve_ivp(lambda z,y:[y[1]/P(z),W(z)*y[0]],(Z[0],12.),y0,events=ev,rtol=1e-9,atol=1e-12); out.append('c=%g: %s'%(c,'focus at Z=%.3f'%k.t[-1] if k.status==1 else 'none to 12'))
    print(f,'a=%.4f'%s.a,out,flush=True)
