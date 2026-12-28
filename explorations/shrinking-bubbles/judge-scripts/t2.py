from bub import *
from multiprocessing import Pool
bump=lambda x:np.where(np.abs(x)<1,np.exp(1-1/np.maximum(1e-12,1-np.minimum(1,x*x))),0.)
xs=np.linspace(-1,1,20001);I=np.trapezoid(bump(xs),xs)
def fam(A,a,C,q0,d):
    dep=A-q0
    def r(l):
        q=A*bump(l/a)-(A*a*I/2-1)/(I*a)*bump((l-a*C)/a)
        return q-dep*(bump(l/d)-bump((l-2*d)/(d/2))) if d else q
    return r
def job(c):
    A,a,C,q0,d,N,tm=c;L=5.;h=L/N;x=(np.arange(N)+.5)*h
    rp=fam(A,a,C,q0,d);br=([d,1.5*d,2.5*d] if d else [])+[a,a*(C-1),a*(C+1)]
    R,F,_=data(rp,x,br)
    R2,F2,E=data(rp,(np.arange(40)+.5)*1.,br)
    o,y=run(R,F,x,tm,rec=8)
    q=[v for v in o if v[0]!='blowup'];rb=np.array([v[2] for v in q]);k=rb.argmin()
    return c,E,rb.min(),q[k][1],rb[-1],q[-1][1],min(v[3] for v in q),any(v[4] for v in q),q[-1][5],q[-1][6],q[-1][7],o[-1] if o[-1][0]=='blowup' else 'ok'
if __name__=='__main__':
    cs=[]
    for N in(2000,4000):
        cs+=[(5,.6,5,None,0,N,1.),(5,.6,5,.25,.1,N,1.),(5,.6,5,.25,.2,N,1.2),(5,.6,5,0.,.2,N,1.2),(5,.6,5,0.,.1,N,1.),(3,1,8,.25,.03,N,1.)]
    cs=[tuple(c) if c[3] is not None else (c[0],c[1],c[2],0.,0,c[5],c[6]) for c in cs]
    with Pool(4) as p:
        for r in p.imap(job,cs): print("%s E=%.3f rb_min=%.5f at tau=%.3f; rb_end=%.4f tau_end=%.3f; min r anywhere=%.4f trapped=%s con=%.1e ham=%.1e a-b=%.1e %s"%r,flush=True)
