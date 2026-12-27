from flat import *
import sys,os
NT=int(os.environ.get("NT","60"))
def shoot(q,D,m2,y0,x1=60,dense=False):
    ev1=lambda x,y,*a:y[0]; ev1.terminal=True
    ev2=lambda x,y,*a:y[0]-6; ev2.terminal=True
    ev3=lambda x,y,*a:y[4]-1e-7; ev3.terminal=True
    ev4=lambda x,y,*a:(y[1]+D*y[0]) if False else (y[0]-1e-9); ev4.terminal=True
    s=solve_ivp(rhs,(0,x1),y0,args=(q,m2),method='LSODA',rtol=1e-10,atol=1e-14,events=[ev1,ev2,ev3],max_step=.5)
    return s
def cls(q,D,m2,y0):
    s=shoot(q,D,m2,y0)
    return (1 if s.y[1,-1]>0 and not len(s.t_events[0]) else -1),s
def obs(s):
    # mu/r-scale: compute charge Q and mu at UV: phi=A h sqrt(F); integrate h: use A-> r A.. at late x: G=1,h const: phi/h=A r ; Q=E r^2 ; mu=phi/h+Q/r
    i=np.argmin(abs(s.y[0])+1e-3*0+abs(s.y[4]-1)) ;
    r=np.exp(s.t[i]);A,E,G=s.y[2,i],s.y[3,i],s.y[4,i];Q=E*r*r;mu=A*np.sqrt(G)*r+Q/r;M=(1-G)*r**3+Q*Q/r
    return Q/mu**2,M/mu**3,mu
def find(q,D,nth=60,eps=1e-3,kind=None):
    m2=D*(D-3);z,y0=lif(q,m2);w,v=np.linalg.eig(jac(q,m2,y0));ix=[i for i in range(6) if w[i].real>1e-9]
    sols=[]
    if abs(w[ix[0]].imag)>1e-9:
        i=[j for j in ix if w[j].imag>0][0];vv=v[:,i];vv=vv/abs(vv[0]);f=lambda t:y0+eps*(vv*np.exp(1j*t)).real
        ts=np.linspace(0,2*np.pi,nth+1)
    else:
        ix.sort(key=lambda i:w[i].real);a=v[:,ix[0]].real;b=v[:,ix[1]].real;a=a/abs(a[0]);b=b/np.max(abs(b[:5]));
        # tan family: slow mode amplitude 1*eps, fast amplitude spanning decades both signs
        amp=np.r_[-np.logspace(0,-40,nth//4),np.logspace(-40,0,nth//4)]
        f=None
        for sg in (1,-1):
            g=lambda c,sg=sg:y0+eps*(sg*a+c*b)
            sols+=scan(q,D,m2,g,amp)
        return z,w[ix],sols
    return z,w[ix],scan(q,D,m2,f,ts)
def scan(q,D,m2,f,ts):
    out=[];c0=None
    for t in ts:
        c,_=cls(q,D,m2,f(t))
        if c0 is not None and c!=c0 and True:
            lo,hi=tp,t;cl=c0
            for _ in range(48):
                md=(lo+hi)/2;cm,_s=cls(q,D,m2,f(md))
                if cm==cl:lo=md
                else:hi=md
            s=cls(q,D,m2,f(lo))[1];o=obs(s)
            ok=(abs(s.y[4]-1)<.05)&(abs(s.y[0])<.05*s.y[0].max());smin=float(ok.any())
            out.append((float(lo),(c0,c),[float('%.5g'%k) for k in o],'TRUE' if smin else 'false',float('%.3f'%s.y[0].max())))
        c0=c;tp=t
    return out
if __name__=='__main__':
    D=float(sys.argv[1])
    for q in map(float,sys.argv[2:]):
        z,w,s=find(q,D,nth=NT);print('D',D,'q',q,'z %.2f'%z,np.round(w,2));[print('   ',i) for i in s if i[3]=='TRUE'];print('    n_other',sum(i[3]!='TRUE' for i in s));sys.stdout.flush()
