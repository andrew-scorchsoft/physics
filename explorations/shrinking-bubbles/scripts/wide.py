"""Wider, adversarial search for negative-energy bubbles that fail to bounce. Uses the judge's evolver (bub.py).
New here: starting speeds (momentum constraint solved), nonzero mass at infinity, energy in Horowitz-Lu's
normalisation from the Einstein-frame mass, a mass/horizon check on every run, and a hill-climb instead of plain sampling.
Units: r_bubble = 1 at the start. E here is HL's E = m + mu (the judge's and bubble_kick's E is twice this)."""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','judge-scripts'))
from bub import *
bump=lambda x:np.where(np.abs(x)<1,np.exp(1-1/np.maximum(1e-12,1-np.minimum(1,x*x))),0.)
xs=np.linspace(-1,1,20001);I=np.trapezoid(bump(xs),xs)
def step(x): # smooth 0->1 on (0,1)
    x=np.clip(x,1e-9,1-1e-9);u=np.exp(-1/x);v=np.exp(-1/(1-x));return u/(u+v)
class Data:
    """p: dict q0,w0 (bump at bubble), bumps [(centre,width,dr')..], m (r'^2=1-2m/r far out), v,wv,cv (rdot/r), u,wu,cu (fdot/f)."""
    def __init__(s,p,x,Lfar=200.):
        s.p=p;s.ok=False;s.x=x
        bs=p['bumps'];s.end=max([p['w0']]+[c+w for c,w,_ in bs]);s.m=p.get('m',0.)
        # last bump fixes r'(inf)=1: fixed-point iteration (exact in one step when m=0)
        s.last=1-I*p['q0']*p['w0']/2-sum(d for _,_,d in bs[:-1])
        for _ in range(30):
            r=s.rsolve(s.end+1.)
            if r is None or 1-2*s.m/r[0]<=0: return
            e=np.sqrt(1-2*s.m/r[0])-r[1];s.last+=e
            if abs(e)<1e-9: break
        else: return
        s.solve(x,Lfar)
    def rpp(s,l,r):
        p=s.p;q=p['q0']*bump(l/p['w0']);bs=p['bumps']
        for i,(c,w,d) in enumerate(bs):
            q=q+(d if i<len(bs)-1 else s.last)/(w*I)*(bump((l-c)/w)+bump((l+c)/w))
        if s.m: q=q+s.m/r**2*step(l-s.end)
        return q
    def rsolve(s,L):
        so=solve_ivp(lambda l,y:[y[1],float(s.rpp(l,y[0]))],[0,L],[1.,0.],method='RK45',rtol=1e-9,atol=1e-11,max_step=min(.1,s.p['w0']/6),events=None)
        if (so.y[0]<.02).any(): return None
        return so.y[:,-1]
    def vel(s,l):
        p=s.p;e=lambda c,w:bump((l-c)/w)+bump((l+c)/w)
        def d(c,w):
            h=1e-4*w;return ((bump((l+h-c)/w)-bump((l-h-c)/w))+(bump((l+h+c)/w)-bump((l-h+c)/w)))/(2*h)
        V=p.get('v',0.);U=p.get('u',0.)
        a=V*e(p.get('cv',0.),p.get('wv',1.))/2;ap=V*d(p.get('cv',0.),p.get('wv',1.))/2
        b=U*e(p.get('cu',0.),p.get('wu',1.))/2;bp=U*d(p.get('cu',0.),p.get('wu',1.))/2
        return a,ap,b,bp # rdot/r, fdot/f and derivatives
    def at(s,l,r,p,f,g):
        a,ap,b,bp=s.vel(l);G=g/f
        return (bp+b*G+2*(ap+a*p/r))/(G+2*p/r),a,b
    def solve(s,x,Lfar):
        moving=s.p.get('v',0.) or s.p.get('u',0.)
        def F(l,y):
            r,p,f,g=y;k=float(s.rpp(l,r));K=0.
            if moving and l<20:
                A,a,b=s.at(l,r,p,f,g);K=A*(b+2*a)+a*a+2*a*b
            return [p,k,g,-f*(2*k/r+(p*p-1)/r**2-K)-2*g*p/r]
        l0=1e-4;q=float(s.rpp(0.,1.));y=[1+q*l0*l0/2,q*l0,l0,1.]
        X=max(s.end,s.p.get('cv',0)+s.p.get('wv',0),s.p.get('cu',0)+s.p.get('wu',0),x[-1])+1.5
        so=solve_ivp(F,[l0,X],y,method='DOP853',rtol=1e-10,atol=1e-12,max_step=min(.05,s.p['w0']/6),dense_output=True)
        if not so.success or so.t[-1]<X or (so.y[2]<=0).any() or (so.y[0]<.02).any(): return
        z=so.sol(x);s.R,s.F=z[0],z[2]
        A,a,b=s.at(x,*z) if moving else (0*x,0*x,0*x);s.V=(A,b,a)
        so2=solve_ivp(F,[X,Lfar],so.y[:,-1],method='DOP853',rtol=1e-10,atol=1e-12)
        r,p,f,g=so2.y[:,-1]
        if f<=0 or p<=0: return
        fr=g/p;fi=f+fr*r
        if fi<=0: return # f would turn negative further out: not valid data
        S=r*np.sqrt(f/fi);Sp=np.sqrt(f/fi)*(p+r*g/(2*f));mu=fr*r*r/fi/-2
        s.E=S/2*(1-Sp**2*fi/f)+1.5*mu*mu/r;s.finf=fi;s.mono=(so.y[1]>-1e-9).all();s.ok=True
def evolve(d,tmax=3.,cfl=.25,eps=.3,rec=8,stop=True):
    """returns dict: rmin, tau at min, bounced, trapped, blow-up, worst (M-E) in region of trust, horizon bound S_h/2/E, constraint"""
    x=d.x;h=x[1]-x[0];y=np.array([0*x,np.log(d.F/x),np.log(d.R),d.V[0],d.V[1],d.V[2]]);t=0;tau=0;n=0;L=x[-1]
    ax0=lambda u:(9*u[0]-u[1])/8;o=dict(rmin=9,taumin=0,trapped=False,blow=False,Mmax=-9,hz=0,con=0,rend=1,taut=None,Etrap=None)
    while t<tmax:
        if n%rec==0:
            k=max(10,int((L-t)/h)-20);a,b,s_,at,bt,st=y;rb=float(np.exp(ax0(s_)))
            if rb<o['rmin']: o['rmin']=rb;o['taumin']=tau
            o['rend']=rb;sx=deriv(s_,h)[0];bx=deriv(b,h)[0]
            th=2*st+bt+2*sx+1/x+bx;tm=2*st+bt-2*sx-1/x-bx
            f=x*np.exp(b)/d.finf;S=np.exp(s_)*np.sqrt(f)
            q=np.exp(-2*a)/f*(S/2)**2*((2*sx+1/x+bx)**2-(2*st+bt)**2);M=S/2*(1-q)
            o['Mmax']=max(o['Mmax'],float(np.nanmax(M[4:k])-d.E));o['con']=max(o['con'],float(np.abs(con(y,x,h)[4:k]).max())) if not o['trapped'] else o['con']
            j=np.where((th[:k]<0)&(tm[:k]<0))[0]
            if len(j) and not o['trapped']: o['trapped']=True;o['taut']=tau;o['hz']=float(S[j].max()/2/d.E);
            if o['trapped'] or (stop and rb>1.05*o['rmin'] and tau>o['taumin']+.02 and ax0(st)>0): break
        dt=cfl*h
        with np.errstate(all='ignore'):
            k1=rhs(y,x,h,eps);k2=rhs(y+dt/2*k1,x,h,eps);k3=rhs(y+dt/2*k2,x,h,eps);k4=rhs(y+dt*k3,x,h,eps);yn=y+dt/6*(k1+2*k2+2*k3+k4)
        if not np.isfinite(yn).all(): o['blow']=True;break
        tau+=dt*(np.exp(ax0(y[0]))+np.exp(ax0(yn[0])))/2;y=yn;t+=dt;n+=1
    o['bounced']=o['rend']>1.0001*o['rmin'] and not o['trapped'];o['tau']=tau;o['t']=t;return o
def grid(N=700,L=7.): h=L/N;return (np.arange(N)+.5)*h
