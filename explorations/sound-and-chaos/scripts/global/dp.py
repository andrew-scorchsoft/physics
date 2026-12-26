# Dynamic programming for the global minimum of E over ALL profiles phi(b) in [pmin,pmax], fixed b_h,Q (n=2, scale-invariant Robin W)
import numpy as np
n,d=2,3
def dp(X,W,bh,pmin,pmax,b0,dt=0.01,h=0.006,pcap=40,save=None):
    ph=np.arange(pmin,pmax+h/2,h); N=len(ph); Nt=int(round(np.log(bh/b0)/dt)); dt=np.log(bh/b0)/Nt
    J=int(pcap*dt/h)+2; r=np.zeros(N); ed=np.exp(-d*dt); wt=(1-ed)/(d*n)
    # exact weights for linear-in-t X: int_0^dt X e^{-ds}ds/n = wt*(X0+ (X1-X0)*kap)
    kap=((1-ed*(1+d*dt))/(d*d*dt))/((1-ed)/d); out=[]
    X1=X(ph,bh)
    for k in range(Nt):
        b=bh*np.exp(-(k+1)*dt); X0=X(ph,b)
        A=ed*r
        best=np.full(N,-1e99); M=np.full((2*J+1,N),-1e99)
        for j in range(-J,J+1):
            i0,i1=max(0,-j),min(N,N-j)
            idx=slice(i0,i1); jd=slice(i0+j,i1+j)
            pen=np.exp(-(j*h)**2/(2*n*dt))
            half=np.exp(-(j*h)**2/(4*n*dt)) # 1/q inside the running cost (midpoint)
            M[j+J,idx]=A[jd]*pen-wt*(X0[idx]*(1-kap)+X1[jd]*kap)*half
        a=np.argmax(M,0); best=M[a,np.arange(N)]
        ok=(a>0)&(a<2*J); I=np.where(ok)[0]; m=M[a[I]-1,I]; p=M[a[I]+1,I]; c=best[I]; den=m-2*c+p
        g=(m>-1e90)&(p>-1e90)&(den<0); best[I[g]]=c[g]-(m[g]-p[g])**2/(8*den[g])
        r=np.maximum(best,0); X1=X0
        if save and (k+1)%save==0 or k==Nt-1:
            E=3*b**-3*(1+ph**2/4-r)+1.5*W(ph/b); out.append((b,E.copy()))
    return ph,out
if __name__=='__main__':
    import sys
    mode=sys.argv[1]
    if mode=='GR':
        a=float(sys.argv[2]); s3=np.sqrt(3); bh=(1+a)**-.75*1.0
        # GR units: b=p/(a(1-p)^{1/4}), p=a/(1+a): b_h=(1+a)^{-3/4}
        Q2=3*a*(1+a)**3; X=lambda p,b:-6*np.cosh(p/s3)+Q2*b**4*np.exp(-p/s3)/2
        W=lambda al:al**3/(6*s3); C0=3*(1+a)**3
        g=lambda b:None
        from scipy.optimize import brentq
        sol=lambda b:-(s3/2)*np.log(1-brentq(lambda p:p/(a*(1-p)**.25)-b,0,1-1e-12))
        lo,hi=float(sys.argv[3]),float(sys.argv[4])
    else:
        from t4 import Th
        ep,z=float(sys.argv[2]),float(sys.argv[3]); T=Th(z,ep); bh=z; C0=T.C0; W=T.W
        X=lambda p,b:T.U(p)+C0*b**4*T.K(p)/2
        sol=lambda b:4*T.s*(np.sqrt(1+b)-1); phh=sol(z)
        lo,hi=-float(sys.argv[4]),phh*float(sys.argv[5])
    b0=bh*float(sys.argv[6]); h=float(sys.argv[7]); dt=float(sys.argv[8])
    ph,out=dp(X,W,bh,lo,hi,b0,dt=dt,h=h,save=max(1,int(0.7/dt)))
    print(mode,sys.argv[2:],'C0 of solution %.5f'%C0)
    for b,E in out:
        i=np.nanargmin(E); ii=np.argmin(abs(ph-sol(b)))
        print(' b/bh %.3f  min_phi E=%.5f at phi=%.3f (solution phi=%.3f, E there %.5f)'%(b/bh,E[i],ph[i],sol(b),E[ii]))
