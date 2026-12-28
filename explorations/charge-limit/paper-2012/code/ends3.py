# Method 2: Newton on (ln s0, ln w, rs) so that the regular solution enters the scaling throat with
# no amplitude in its three growing modes at x=rs-r=rs e^-T.
import numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from scipy.integrate import solve_ivp
from ends import Es,modes,fixed,rM,guess_min
from anal import load
m2=100.
def shoot(s0,w,g,r1,m2=m2,rt=1e-12):
    b0=np.sqrt(m2)*w/g; r=1e-3/max(1,w,s0)
    y=[s0+(m2-g*g*b0*b0)*s0*r*r/6,(m2-g*g*b0*b0)*s0*r/3,b0+g*g*b0*s0*s0*r*r/6-b0*(g*b0*s0*r)**2/8,g*g*b0*s0*s0*r**3/3,1+r*r-r*r*(m2+g*g*b0*b0)*s0*s0/12]
    def f(r,y):
        s,p,h,E,N=y; dl=r/4*(p*p+(g*h*s/N)**2)
        dN=(1-N)/r+3*r-r/4*(N*p*p+m2*s*s+(g*h*s)**2/N+(E/r**2)**2)
        return [p,(m2-(g*h)**2/N)*s/N-p*(2/r+dN/N+dl),E/r**2-h*dl,(r*g*s)**2*h/N,dN]
    ev=lambda r,y:y[4]-1e-13; ev.terminal=True
    return solve_ivp(f,(r,r1),y,method='DOP853',rtol=rt,atol=1e-15,events=ev)
def res(v,q,T,full=0):
    rs=v[2]; g=10*q
    if rs<=guess_min(q)/1.002 or max(v[:2])>6: return None
    x=rs*np.exp(-T); z=shoot(np.exp(v[0]),np.exp(v[1]),g,rs-x)
    if z.status!=0: return None
    s,p,h,E,N=z.y[:,-1]; Y=np.array([s/np.sqrt(x),p*np.sqrt(x),h/x,N/x**2,(E-Es(rs))/x])
    try: Ys,k,w,V,J=modes(q,rs)
    except ValueError: return None
    i=np.argsort(-w.real)
    c=[(V[:,j].real@(Y-Ys))/np.sum(np.abs(V[:,j].real*Ys)) for j in i]
    return np.array(c) if full else np.array(c[:3])
def newton(q,v,T,it=25):
    v=np.array(v,float); f=res(v,q,T)
    if f is None: return None
    for n in range(it):
        J=np.zeros((3,3))
        for j in range(3):
            d=np.zeros(3);d[j]=3e-6*np.exp(-1.3*T); a=res(v+d,q,T);b=res(v-d,q,T)
            if a is None or b is None: return None
            J[:,j]=(a-b)/(2*d[j])
        st=np.linalg.solve(J,-f);l=1.
        while l>1e-4:
            fn=res(v+l*st,q,T)
            if fn is not None and np.linalg.norm(fn)<np.linalg.norm(f)*(1-1e-4*l): break
            l/=2
        else: break
        v=v+l*st;f=fn
        if np.linalg.norm(f)<1e-11: break
    return v,np.linalg.norm(f)
def report(q,v,T,e):
    rs=v[2];c=res(v,q,T,1)
    print('%.5g T%.1f err %.0e r*=%.7f M*=%.6f N*=%.6f om*=%.5f s0=%.8f w=%.8f k=%.4f rBF=%.5f irr=%s'%(q,T,e,rs,10*(rs+2*rs**3),2.5*Es(rs)/q,20*q*np.sqrt(1+3*rs*rs),np.exp(v[0]),np.exp(v[1]),fixed(q,rs)[1],guess_min(q)/1.002,np.round(c[3:],3)),flush=True)
def best(q,v0,T,rel=(0,1e-4,-1e-4,1e-3,-1e-3,4e-3,-4e-3)):
    B=None
    for d in rel:
        v=np.array(v0);v[2]*=1+d; r=newton(q,v,T)
        if r is None or r[1]>1e-7: continue
        c=np.max(np.abs(res(r[0],q,T,1)[3:]))
        if B is None or c<B[2]: B=(r[0],r[1],c)
        if d==0 and c<0.03*np.exp(-.4*(T-4)): break
    return B
def fromwalk(f,q,Ts=(6,7,8,9,10),row=-1):
    a=load(f)[row]; v=[np.log(a[0]),np.log(a[1]),max(rM(a[2]),guess_min(q)*1.001)]
    for T in Ts:
        r=best(q,v,T)
        if r is None: print(q,T,'fail',flush=True);continue
        v=r[0]; report(q,v,T,r[1])
    return v
if __name__=='__main__':
    for q in sys.argv[1:]:
        fromwalk('../out/'+('main_' if float(q)>.5845 else 'reddn_')+q+'.txt',float(q))
