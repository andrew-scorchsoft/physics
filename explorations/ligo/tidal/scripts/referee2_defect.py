"""Referee 2: at the critical cap, put one defect (soft slice or extra jump, small to large) at many places on either side of the big jump.
Report the best dlnM/dlnp_c at 1.4 suns, minus the plain family's. Positive would mean a lower cap. The deeper the defect the more it departs from the family."""
from referee2_crit import *
def slopeat(T,h):
    a,b,c=T.star(h-2e-4,1,100),T.star(h+2e-4,1,100),T.star(h,1,100); return log(b['M']/a['M'])/log(b['p']/a['p']),c
def run(model,nt,s,side,kind,x,size,w=.12):
    """side 0: x in (0,1) in log p from nt to the 2-sun centre; side 1: x in units of log p beyond the jump"""
    E=EOS(model,nt); p0=E.p; pt=run.pt
    def lay(E,p1):       # defect at p1, thickness w in log p for a slice
        if p1>E.p*1.0001: E.css(s,p1=p1)
        if kind=='jump': E.jump(size*E.e)
        else: E.css(s*(1-size),p1=E.p*exp(w))
    if side==0: lay(E,p0*(pt/p0)**x)
    h=reach(E.copy().css(s),2.)
    if h is None or h<=E.h: return None
    E.css(s,h1=h); P=E.p
    def T(de):
        t=E.copy().jump(de)
        if side==1: lay(t,P*exp(x))
        return t.css(s)
    def v(d):
        f=lambda l:T(exp(l)).star(E.h+d,1,60)['M']-1.4
        if f(-6)<0 or f(5)>0: return -9,None
        t=T(exp(brentq(f,-6,5,xtol=1e-11))); return slopeat(t,E.h+d)
    d0=run.d; G=[(v(d),d) for d in d0*np.array([.6,.75,.9,1,1.12,1.3,1.6])]; j=max(range(7),key=lambda i:G[i][0][0]); a=G[max(j-1,0)][1];b=G[min(j+1,6)][1]
    r=minimize_scalar(lambda d:-v(d)[0],bounds=(a,b),method='bounded',options=dict(xatol=1e-4)); q=v(r.x); return q[0],q[1]['ok']
if __name__=='__main__':
    model,nt=sys.argv[1],float(sys.argv[2]); s2,s,S=crit(model,nt,1); run.pt=first(model,nt,s).p; run.d=S['dh']; b=run(model,nt,s,0,'jump',.5,0.)[0]
    best=[]; n=0
    for side in (0,1):
        for x in (np.linspace(.0,.93,9) if side==0 else (0.,.05,.15,.3,.5,.7,.9,1.1)):
            for kind,sizes in (('jump',(.01,.1,.3,.8)),('slice',(.05,.3,.7,.95))):
                for z in sizes:
                    try: r=run(model,nt,s,side,kind,x,z)
                    except (TypeError,ValueError,OverflowError): r=None
                    if r: n+=1; best.append((r[0]-b,r[1],side,kind,round(float(x),2),z))
    best.sort(reverse=True); print(model,nt,'cap %.4f'%s,'plain %.1e'%b,'defects tried',n,'that help',sum(t[0]>2e-6 for t in best),'best five',[(('%.1e'%t[0]),)+t[1:] for t in best[:5]],flush=True)
