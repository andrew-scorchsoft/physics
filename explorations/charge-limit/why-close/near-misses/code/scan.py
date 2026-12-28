from star import *
import sys
def F(P0,A0,q,D,R):
    s=shoot(P0,A0,q,D,R=R)
    r=s.t[-1]; y=s.y[:,-1]
    if s.status!=0: return (1e3 if y[4]>0 and len(s.t_events[1])==0 and len(s.t_events[0])==0 else (-1e3 if len(s.t_events[1]) else np.nan)),y,r
    return (D*y[4]+r*y[5])*r**(3-D)/P0,y,r
def roots(P0,q,D,R,As):
    v=[F(P0,a,q,D,R)[0] for a in As]; out=[]
    for i in range(len(As)-1):
        if np.isfinite(v[i]) and np.isfinite(v[i+1]) and v[i]*v[i+1]<0:
            a,b=As[i],As[i+1]; fa=v[i]
            for _ in range(48):
                c=(a+b)/2; f=F(P0,c,q,D,R)[0]
                if not np.isfinite(f): break
                if f*fa>0:a=c
                else:b=c
            _,y,r=F(P0,a,q,D,R)
            out.append((a,y[0],y[3],q*y[2]/np.sqrt(y[1])))
    return out
if __name__=="__main__":
    D=float(sys.argv[1]); R=float(sys.argv[2]); 
    for x in sys.argv[3:]:
        q=float(x)*D
        for P0 in [0.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,1.,1.2,1.5,2.]:
            rs=roots(P0,q,D,R,np.linspace(0.02,1.6,40)*D/q)
            print(x,P0,' '.join('(%.4f M%.4f Q%.4f w/D%.4f)'%(a,m,Q,w/D) for a,m,Q,w in rs[:3]),flush=True)
