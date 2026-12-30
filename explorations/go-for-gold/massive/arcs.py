"""a_N(t)=contour integral ds/(2 pi i) M/(s-2+t/2)^(N+1), |s-2+t/2|=R: the coefficient of s^N at fixed t (tree, m=1), for all helicities.
REP: one representative of each class under parity, time reversal and particle exchange (these only change signs)."""
import numpy as np,itertools,bigamp as A
ALL=list(itertools.product(range(-2,3),repeat=4))
def orbit(h):
    a,b,c,d=h;o=[(a,b,c,d),(c,d,a,b),(b,a,d,c),(d,c,b,a)];return o+[tuple(-v for v in k) for k in o]
REP=sorted({max(orbit(h)) for h in ALL})
def arcs(t,x,b2,b3,hel=REP,Ns=(2,3,4,5),R=80.,n=8):
    """uses M(s*)=M(s)* for our real polarisation convention: only the upper half circle is evaluated"""
    c=2-t/2;w=np.exp(2j*np.pi*(np.arange(n//2)+.5)/n)
    M=A.amps(c+R*w,t,x,b2,b3,hel);return np.stack([(M*w**-N).real.mean(-1)/R**N for N in Ns],-1)
if __name__=="__main__":
    import time
    print(len(REP))
    for x in(1.,.5):
      for bb in((.1,.2),(.25,.25),(1.1,.4)):
        t0=time.time();a=arcs(-1.,x,*bb);a2=arcs(-1.,x,*bb,R=50.,n=12)
        print("x",x,"b",bb,"R-indep",abs(a-a2).max(0),time.time()-t0)
        for k,N in enumerate((2,3,4,5)):
            v=abs(a[:,k]);o=np.argsort(-v)[:8];print("  N",N,"max",v.max(),[(REP[j],round(float(a[j,k]),5)) for j in o] if v.max()>1e-9 else '')
