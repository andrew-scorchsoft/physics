# Realistic search. Units MeV/fm^3; masses in Msun, radii km. Crust+nuclear matter as polytropes, then first-order jump, then constant c_s^2 core.
import numpy as np,sys,time
from scipy.integrate import solve_ivp
k=1.3234e-6; MS=1.4766
class E:
    def __init__(s,G1,G2,n2,pt,jump,c2,smooth=0):
        # rest mass density in MeV/fm3 (m n); n0 -> 150.2 ; p(n0)=p0
        r0=150.2;p0=2.9;s.sg=[(0,1.45,p0,r0)];r2=n2*r0;s.sg.append((p0,G1,p0,r0));p2=p0*(n2)**G1;s.sg.append((p2,G2,p2,r2))
        s.a=[0];  # eps=(1+a)rho+p/(G-1), continuity of eps
        for i in (1,2):
            _,G0,pr,rr=s.sg[i-1];P=s.sg[i][0];rh=s.sg[i][3];G=s.sg[i][1]
            s.a.append(s.a[-1]+P/rh*(1/(G0-1)-1/(G-1)))
        s.pt=pt;s.et=s.had(pt)[0];s.j=jump*s.et;s.c2=c2;s.sm=smooth
    def had(s,p):
        i=2 if p>s.sg[2][0] else 1 if p>s.sg[1][0] else 0
        _,G,pr,rr=s.sg[i];rh=rr*(max(p,1e-30)/pr)**(1/G);e=(1+s.a[i])*rh+p/(G-1);return e,G*p/(e+p)
    def __call__(s,p):
        if p<s.pt: return s.had(p)
        if s.sm:
            w=s.j*s.sm
            if p<s.pt+w: return s.et+(p-s.pt)/s.sm,s.sm
            return s.et+s.j+(p-s.pt-w)/s.c2,s.c2
        return s.et+s.j+(p-s.pt)/s.c2,s.c2
def star(E,pc,mode=False,tol=1e-7):
    br=[b for b in ([E.pt+E.j*E.sm] if E.sm else [])+[E.pt,E.sg[2][0],E.sg[1][0]] if b<pc*(1-1e-9)]+[1e-6]
    r=1e-3;e,c=E(pc);y=[pc,4*np.pi/3*k*e*r**3]+([1.,3/r*c*(e+pc)/r**2,0.] if mode else []);node=False
    def rhs(r,y):
        p,m=y[:2];e,c=E(p);f=1-2*m/r;x=(m+4*np.pi*k*r**3*p)/(r*r*f);d=[-(e+p)*x,4*np.pi*k*r*r*e]
        if mode:
            z,q,nu=y[2:];w=e+p;W=np.exp(3*nu)/np.sqrt(f)/r**2
            Q=W*(w*x*x+4*x*w/r-8*np.pi*k*w*p/f);d+=[q/(W*c*w),-Q*z,x]
        return d
    for b in br:
        ev=lambda r,y:y[0]-b
        ev.terminal=True;ev.direction=-1
        s=solve_ivp(rhs,(r,60),y,events=ev,rtol=tol,atol=[1e-9,1e-10]+([1e-9,1e-14,1e-9] if mode else []))
        r=s.t[-1];y=s.y[:,-1].copy();y[0]=b*(1-1e-10)
        if mode: node|=bool((s.y[2]<=0).any())
    return (y[1]/MS,r,(not node) and y[3]>=0) if mode else (y[1]/MS,r)
def test(par):
    e=E(*par)
    if e.had(e.pt)[1]>1: return None
    lo=np.geomspace(20,e.pt*.9999,14);L=np.array([star(e,p) for p in lo]);M,R=L.T
    if np.any(np.diff(M)<=0) or M[-1]<2.0 or M[0]>1.4: return None
    R14=np.interp(1.4,M,R)
    if not 11<=R14<=13.6: return None
    hi=e.pt*np.geomspace(1.0001,12,30);H=np.array([star(e,p) for p in hi]);m,rr=H.T
    if m[1]>=m[0]: return None
    up=np.where(np.diff(m)>0)[0]
    if not len(up): return None
    t=up.max()+1;return par,R14,M[-1],R[-1],MS*M[-1]/R[-1],m[t],rr[t],MS*m[t]/rr[t],hi[t]
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1]));t0=time.time();n=0;out=[]
    while time.time()-t0<55:
        par=(rng.uniform(2.2,3.6),rng.uniform(2.,3.6),rng.uniform(1.4,2.6),rng.uniform(60,350),rng.uniform(.3,1.3),1.);n+=1
        try:o=test(par)
        except Exception: continue
        if o: out.append(o)
    bad=[o for o in out if o[5]<o[2] and o[7]>o[4]]
    print('seed',sys.argv[1],n,'EoS tried;',len(out),'pass M>=2, R1.4 in 11-13.6 km and have a separate second family;',len(bad),'counterexamples')
    for o in bad[:3]: 
        e=E(*o[0],smooth=.01);s=star(e,o[8]*.97+.03*e.pt+e.j*.01,True)
        print(' par',np.round(o[0],3),'R1.4=%.2f heaviest M=%.3f R=%.2f C=%.4f | second M=%.3f R=%.2f C=%.4f'%o[1:8],'| independent mode test just below 2nd peak: M=%.3f stable=%s'%(s[0],s[2]))
