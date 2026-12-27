"""Predictions with nothing fitted, compared with field.c runs.
S = m^2 + k2*S. k2 = mean-square weight between successive elements shared by both histories:
 volume-only: r^2, r=eps a G_reg (exact). Links (Johnston): lam^2 e^-V + (g^2 - lam^2 e^-2V) (leading order in lam)."""
import sys,glob,numpy as np; sys.path.insert(0,"../solve")
from renewal import hat,unhat; from green import data,green,C
h=.02
def conv(A,B): return h*np.array([np.dot(A[1:j],B[j-1:0:-1]) if j>1 else 0. for j in range(len(A))])
def solve(src,K):          # I = src + K*I
    I=src.copy()
    for j in range(1,len(K)): I[j]=src[j]+h*np.dot(K[1:j],I[j-1:0:-1])
    return I
def grid(T): return (np.arange(int(T/h))+.5)*h
def sm(f): return (np.r_[f[0],f[:-1]]+2*f+np.r_[f[1:],f[-1]])/4   # centred smoothing; renewal.py's pairing shifts by h/2
def john(m2,T):
    lam=m2/(2*np.pi*6**.5); t=grid(T); e=np.exp(-C*t**4); H=hat(e,h)
    g=unhat(solve(-lam*H,-lam*H),h); g=sm(g)
    return t,g,lam**2*e+g*g-lam**2*e*e
def L5(eps,T):
    b,a=data(5,{4:230,5:-80}); t=grid(T); r=eps*a*green(t*eps**.25,b,a); return t,r,r*r,a
def runs(pat):
    d={}
    for f in sorted(glob.glob(pat)):
        for l in open(f):
            if l[0]=="#": continue
            n,x,c,m,s,ln,k=l.split(); d.setdefault((n,float(x)),[]).append([float(v) for v in (c,m,s,ln,k)])
    return {k:np.array(v) for k,v in d.items()}
def show(d,n,x,th_m,th_s):
    A=d[(n,x)]; w=A[:,0]/A[:,0].sum(); s2=(w*A[:,2]**2).sum(); se=(A[:,2]**2).std()/len(A)**.5/2/s2**.5
    print(f"  {n:9s} {x:5.1f} mean {(w*A[:,1]).sum():10.3e} (th {th_m:10.3e})  rms {s2**.5:.3e}+-{se:.0e} (th {th_s:.3e})  kurt {np.median(A[:,4]):.2f}  typ/rms {np.exp((w*A[:,3]).sum())/s2**.5:.2f}")
if __name__=="__main__":
    d=runs("data/tip_*.txt"); T=21.
    for m2 in (.5,1.,2.,4.):
        t,g,k2=john(m2,T); K=hat(k2,h); S=unhat(solve(K,K),h); S=sm(S)
        print("Johnston massive, m^2 l^2 =",m2,"asymptotic rms rate .1275 m^2 =",.1275*m2)
        for x in (3.5,6.5,9.5,12.5,15.5,18.5):
            q=abs(t-x)<.5; w=t[q]**3; show(d,f"J_{m2:g}",x,np.average(g[q],weights=w),np.average(S[q],weights=w)**.5)
    for e in ("1","0.3","0.1","0.03"):
        print("L5 full operator eps",e,"(kurtosis and typical size)")
        for x in (6.5,12.5,17.5): show(d,"L5n_"+e,x,np.nan,np.nan)
    d=runs("data/cone_*.txt"); T=13.98; P=5.
    n=int(T/h); tt=np.arange(n+1)*h; Jt=np.where(tt<P,np.sin(2*np.pi*tt/P),0)
    def cone(t,r,k2,a,names):
        m=(Jt+conv(hat(r,h),Jt))/a; S=solve(m*m,hat(k2,h))
        for nm in names:
            for x in (2.5,4.5,6.5,8.5,10.5,11.5):
                q=abs(tt-x)<.5; w=(T-tt[q])**3; show(d,nm,x,np.average(m[q],weights=w),np.average(S[q],weights=w)**.5)
    print("smooth homogeneous source, cone runs")
    for e in (.3,.1): t,r,k2,a=L5(e,T); cone(t,r,k2,a,[f"L5V_{e:g}",f"L5n_{e:g}"])
    cone(*john(1.,T),1.,["J_1"])
    print("Johnston massless, no inversion, source 1: noise/mean")
    a0=1/(2*np.pi*6**.5); H=a0*hat(np.exp(-C*grid(T)**4),h)
    for x in (4.5,7.5,10.5,11.5):
        A=d[("J0",x)]; w=A[:,0]/A[:,0].sum(); m=(w*A[:,1]).sum(); v=(w*A[:,2]**2).sum()
        q=abs(tt-x)<.5; ww=(T-tt[q])**3; M=h*np.cumsum(H); mm=np.average(M[q],weights=ww); m2=np.average(M[q]**2,weights=ww)
        print(f"  t {x} mean {m:.3f} (th {mm:.3f}) sd {max(v-m*m-(m2-mm*mm),0)**.5:.4f} (independent-link th {(a0*mm)**.5:.4f}) rel {max(v-m*m-(m2-mm*mm),0)**.5/m:.4f}")
