# follow the critical (edge) trajectory for very long distances by restarting: does it run to Lifshitz (R->inf) or stay at AdS2xR2?
from lib import *
import sys,time
from scipy.integrate import solve_ivp
from trace import trace
from bvp import eos
from lif import lif_b
from scipy.optimize import brentq
import math
def rh(y,u,x,b):
    t,s,c,A,e2=u[3],u[4],u[5],u[6],u[7];Ri=math.exp(-2*u[1]);th=t+s+c;E1=A*A*Ri;E2=e2*e2
    w=x*A
    if w>1:
        u2=w*w-1;r=math.sqrt(u2);n=u2*r/3
        if r<.08:P=r*u2*u2*(1/15+u2*(-1/42+u2/72))
        else:P=w*n-(w*r*(2*w*w-1)-math.acosh(w))/8
        E=w*n-P
    else:n=E=P=0
    return [t,s,c,-t*th-Ri+3+E1+E2+.5*b*(E+3*P),-s*th-Ri+3+E1-E2-.5*b*(E-P),-c*th+3-E1-E2-.5*b*(E-P),e2-A*t,-e2*(s+c)+.5*b*x*n]
def fate(u,x,b,L=150):
    up=lambda y,u,*_:u[4]-.45;up.terminal=True   # leaves towards the boundary: A falls
    dn=lambda y,u,*_:u[3]+u[4]+u[5]+6;dn.terminal=True
    s=solve_ivp(rh,(0,L),u,args=(x,b),method='DOP853',rtol=1e-9,atol=1e-11,events=[up,dn],dense_output=True)
    return (1 if len(s.t_events[0]) else -1 if len(s.t_events[1]) else 0),s
def follow(x,b,Ymax=400,tl=50):
    r=trace(x,b,amax=1.4);R0,w0=r[-1,0],r[-1,1];o,T=shoot(R0,w0/x,x,b,1e-10,9.,True)
    k=np.searchsorted(T[:,0],.3*T[-1,0]);v=T[k];u=np.array([*v[1:7],v[7]/np.exp(v[1]),v[8]/np.exp(v[1])]);y=v[0];t0=time.time();out=[]
    # after dropping tau offset (only shifts), bisect in A
    while y<Ymax and time.time()-t0<tl:
        u[0]=0;d=1e-3 if y>v[0]+1 else 1e-4;lo,hi=-d,d
        g=lambda e:(lambda q:q)(fate(u+np.array([0,0,0,0,0,0,e,0]),x,b))
        d=1e-7
        while d<.05:
            lo,hi=-d,d;fl,_=g(lo);fh,_=g(hi)
            if fl!=fh:break
            d*=4
        if fl==fh:print('no bracket',y,fl,fh);break
        for _ in range(38):
            m=(lo+hi)/2;fm,s=g(m)
            if fm==0:break
            if fm==fl:lo=m
            else:hi=m
        L=s.t[-1]*.45;z=s.sol(L);y+=L;u=z.copy();out.append((round(y,1),round(math.exp(min(2*u[1],600)),4),round(u[3],4),round(u[4],4),round(u[6],4)))
        if u[1]>12:break
    return out
if __name__=='__main__':
    for a in sys.argv[1:]:
        x,b=map(float,a.split(','))
        Z=brentq(lambda Z:lif_b(x,Z)[0]-b,1/(1-2/x**2)+1e-6,1e7) if x*x>2 else None
        o=follow(x,b);print(x,b,'Lifshitz Z',Z);[print('   y,R,t,s,A',q,'t/s',round(q[2]/q[3],3) if q[3] else None) for q in o[::max(1,len(o)//10)]+o[-1:]];sys.stdout.flush()
