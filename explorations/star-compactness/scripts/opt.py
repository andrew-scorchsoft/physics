# Search over equations of state 0<c_s^2<=cap for the most compact radially stable star.
# Control: c_s^2 piecewise constant in log-enthalpy h. Stability: zero-frequency Chandrasekhar equation (no node, surface flux>=0).
import numpy as np,sys
def solve(hc,c2,N=700):
    B,K=c2.shape; w0=np.empty((B,K+1));p0=np.empty((B,K+1));w0[:,0]=1;p0[:,0]=0;D=hc/K;a=1+1/c2
    for i in range(K):
        g=np.exp(np.minimum(a[:,i]*D,60)); w0[:,i+1]=w0[:,i]*g; p0[:,i+1]=p0[:,i]+w0[:,i]*(g-1)/a[:,i]
    I=np.arange(B)
    def eos(h):
        i=np.clip((h/D).astype(int),0,K-1);A=a[I,i];g=np.exp(np.minimum(A*(h-i*D),60));w=w0[I,i]*g
        return w,p0[I,i]+w0[I,i]*(g-1)/A,c2[I,i]
    S=np.sqrt(hc);s=S*1e-3;ds=(S-s)/N
    w,p,c=eos(hc-s*s);e=w-p;r=np.sqrt(2*s*s/(4*np.pi*(e/3+p)));m=4*np.pi/3*e*r**3
    scale=np.exp(-3*hc)*w
    y=np.array([r,m,np.ones(B)*1.,3*c*w/scale]) # zeta/r^3-normalised: store zeta/r0^3, flux/r0^0
    r0=r.copy(); y[2]=1.; y[3]=3*c*w*np.exp(-3*(hc-s*s))/r0**0
    bad=np.zeros(B,bool)
    def F(s,y):
        r,m,z,q=y;h=hc-s*s;w,p,c=eos(h);f=1-2*m/r
        dr=2*s*r*(r-2*m)/(m+4*np.pi*r**3*p);dp=-w*(m+4*np.pi*r**3*p)/(r*r*f)
        E=np.exp(-3*h)/np.sqrt(f)/r**2          # e^{(lam+3nu)/2}/r^2
        Q=E*(dp*dp/w-4*dp/r-8*np.pi*w*p/f)
        # zeta = z*r0^3, flux = q*r0^3... scaled by r0^3
        return np.array([dr,4*np.pi*r*r*(w-p)*dr,q/(E*c*w)*dr,-Q*z*dr])
    y[3]=3*y[2]/r0*np.exp(-3*(hc-s*s))/r0**2*c*w
    for k in range(N):
        k1=F(s,y);k2=F(s+ds/2,y+ds/2*k1);k3=F(s+ds/2,y+ds/2*k2);k4=F(np.minimum(s+ds,S*(1-1e-12)),y+ds*k3)
        y=y+ds/6*(k1+2*k2+2*k3+k4);s=s+ds;bad|=~(y[2]>0)
    return y[1]/y[0],(~bad)&(y[3]>=0),y
def run(cap,K,seed,gens=70,B=160,start='rand'):
    rng=np.random.default_rng(seed)
    x=np.c_[rng.uniform(.1,.9,B),rng.uniform(.03,1,(B,K))*cap];sig=.15;best=(0,None)
    P=x
    for g in range(gens):
        C,ok,_=solve(P[:,0],P[:,1:]); C=np.where(ok&np.isfinite(C),C,0);o=np.argsort(-C)[:B//5]
        if C[o[0]]>best[0]: best=(C[o[0]],P[o[0]].copy())
        el=P[o];mu=el[rng.integers(len(el),size=B)];d=el[rng.integers(len(el),size=B)]-el[rng.integers(len(el),size=B)]
        P=mu+.6*d+rng.normal(size=mu.shape)*.08*.94**g*np.r_[1,np.ones(K)*cap]
        P[:,0]=np.clip(P[:,0],.05,2);P[:,1:]=np.clip(P[:,1:],.03,cap);P[0]=best[1] if best[1] is not None else P[0]
    return best
if __name__=='__main__':
    cap=float(sys.argv[1])
    if sys.argv[2]=='base':
        for N in (700,2000):
            h=np.linspace(.1,1.2,1101);C,ok,_=solve(h,np.full((len(h),1),cap),N);i=np.where(ok)[0].max();print('cap',cap,'constant c_s^2=cap: last stable C=%.5f at h_c=%.3f'%(C[i],h[i]),'stable set contiguous',ok[:i+1].all())
    else:
        K=int(sys.argv[2]);b=run(cap,K,int(sys.argv[3]));print('cap %.3f K=%d seed %s best C=%.5f hc=%.3f c2/cap='%(cap,K,sys.argv[3],b[0],b[1][0]),np.round(b[1][1:]/cap,2))
