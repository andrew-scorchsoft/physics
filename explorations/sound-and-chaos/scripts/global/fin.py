# finite-N family (u -> d+k plateau). Global test by DP. phi range [-1.5, phi_h] (optionally C^1 convex extension)
import numpy as np, sys
from dp4 import dp
from numpy.polynomial.legendre import leggauss
class FN:
    def __init__(s,n,N,bh,ep,ext=0):
        s.n,s.d,s.N,s.bh,s.a,s.sig=n,n+1,N,bh,1-ep,1-1/N; s.cp=np.sqrt(2*n*s.a*s.sig/(n-1)); s.ext=ext
        x,w=leggauss(16); s.x=(x+1)/2; s.w=w/2
        # cumulative I on log grid
        s.tg=np.linspace(np.log(1e-3),np.log(bh),6000); bg=np.exp(s.tg); 
        g=lambda b:s.C1(b)*b**s.d/s.q(b)
        dt=s.tg[1]-s.tg[0]; c=np.zeros(6000); tt=s.tg[:-1,None]+dt*s.x[None]; c[1:]=np.cumsum(dt*(g(np.exp(tt))*s.w).sum(1)); 
        from scipy.interpolate import CubicSpline
        s.Is=CubicSpline(s.tg,np.log(c+1e-3**s.d/s.d)); s.C0=1/np.exp(s.Is(np.log(bh))); s.Q2=s.sig*(n-1)*s.C0; s.phh=s.ph(bh)
        if ext:
            h=1e-4; s.U1=(s.U0(s.phh)-s.U0(s.phh-h))/h; s.K1=(s.K0(s.phh)-s.K0(s.phh-h))/h
    def C1(s,b): B=b**(s.n-1); return (1+B/s.N)/(1+B)
    def q(s,b): B=b**(s.n-1); return np.exp(s.a*(s.N*np.log1p(B/s.N)-np.log1p(B)))
    def u(s,b): B=b**(s.n-1); return s.a*(s.n-1)*s.sig*B*B/((1+B/s.N)*(1+B))
    def x_(s,b): return s.C0*np.exp(s.Is(np.log(np.maximum(b,1e-3))))*np.where(b<1e-3,(b/1e-3)**s.d,1)
    def ph(s,b): B=b**(s.n-1); return s.cp*2*np.sqrt(s.N)*np.log((np.sqrt(1+B)+np.sqrt(s.N+B))/(1+np.sqrt(s.N)))
    def b(s,p): S=(1+np.sqrt(s.N))*np.exp(p/(2*s.cp*np.sqrt(s.N))); return np.maximum(((S-(s.N-1)/S)/2)**2-1,0)**(1/(s.n-1))
    def K0(s,p):
        b=s.b(np.maximum(p,0)); B=b**(s.n-1); return s.q(b)/(1+B)**2
    def U0(s,p):
        b=s.b(np.maximum(p,0)); n,d=s.n,s.d; q=s.q(b)
        U=-n*(q*b**d*s.C0*s.C1(b)+(d-s.u(b))*q*q*(1-s.x_(b)))-s.Q2*b**(2*n)*s.K0(p)/2
        return np.where(p>0,U,-n*d-(n-1)*p*p)
    def U(s,p):
        if not s.ext: return s.U0(p)
        D=np.maximum(p-s.phh,0); return s.U0(np.minimum(p,s.phh))+s.U1*D+s.ext*D*D
    def K(s,p):
        if not s.ext: return s.K0(p)
        D=np.maximum(p-s.phh,0); return s.K0(np.minimum(p,s.phh))*np.exp(s.K1/s.K0(s.phh)*D)
    def delta(s): return s.bh**s.d*s.C0*s.C1(s.bh)/s.q(s.bh)
def test(F,dt=0.005,h=0.005,b0=0.15,ext=0.0,verbose=True):
    n,d=F.n,F.d; H=1/F.C1(F.bh); dl=F.delta(); lam=d/(F.C0/H*F.bh**d)
    bald=d*F.bh**-d+d*F.Q2*F.bh**(n-1)/(2*n*(n-1))
    out=run(F,-1.5,F.phh+ext,b0,dt,h)
    mU=F.U(np.linspace(0,F.phh,400)).min()
    print('n %d N %.3f a %.2f bh %.2f | H %.4f uinf %.3f vB2 %.4g RNcurve %.4g lam %.2g phi_h %.2f minU %.4g | C0 %.5f bald %.4g'%(n,F.N,F.a,F.bh,H,F.u(F.bh),dl/2/n,d/(d+(n-1)*H),lam,F.phh,mU,F.C0,bald))
    if verbose:
        for x in out: print('    b %.3f minE %.5f at %.4f (sol %.4f) DP/sol-1 %.1e E(sol) %.5f'%x)
def run(F,pmin,pmax,b0,dt,h,pcap=60):
    n,d=F.n,F.d; bh=F.bh; ph=np.arange(round(pmin/h),int(pmax/h+1e-9)+1)*h
    if pmax-ph[-1]>1e-9: ph=np.append(ph,ph[-1]+h) if F.ext else ph+0.0
    # shift grid so that phi_h is a node
    N=len(ph); T=np.log(bh/b0); Nt=int(round(T/dt)); dt=T/Nt
    U,K=F.U(ph),F.K(ph); X=lambda b:U+F.Q2*b**(2*n)*K/2
    J=int(pcap*dt/h)+2; r=np.zeros(N); ed=np.exp(-d*dt); wt=(1-ed)/(d*n); kap=((1-ed*(1+d*dt))/(d*d*dt))/((1-ed)/d)
    js=np.arange(-J,J+1); pen=np.exp(-(js*h)**2/(2*n*dt)); half=np.sqrt(pen); X1=X(bh); out=[]; mk=set((np.array([.25,.5,.75,.9,1])*Nt).astype(int))
    ar=np.arange(N)
    for k in range(Nt):
        b=bh*np.exp(-(k+1)*dt); X0=X(b); A=ed*r; M=np.full((2*J+1,N),-1e99)
        for jj,j in enumerate(js):
            i0,i1=max(0,-j),min(N,N-j)
            M[jj,i0:i1]=A[i0+j:i1+j]*pen[jj]-wt*(X0[i0:i1]*(1-kap)+X1[i0+j:i1+j]*kap)*half[jj]
        a=np.argmax(M,0); best=M[a,ar].copy(); I=np.where((a>0)&(a<2*J))[0]; m=M[a[I]-1,I];p=M[a[I]+1,I];c=best[I];den=m-2*c+p
        g=(m>-1e90)&(p>-1e90)&(den<0); best[I[g]]=c[g]-(m[g]-p[g])**2/(8*den[g])
        r=np.maximum(best,0); X1=X0
        if k+1 in mk:
            E=d*b**-d*(1+(n-1)*ph**2/(2*n)-r); Ew=np.where(abs(ph)<0.7,E,np.inf); im=np.argmin(Ew); ps=F.ph(b); rs=F.q(b)**2*(1-F.x_(np.array(b)))
            out.append((b,Ew[im],ph[im],ps,np.interp(ps,ph,r)/rs-1,np.interp(ps,ph,E)))
    return out
if __name__=='__main__':
    for k in (0.5,2):
        for lb in (1.,2.,3.,4.):
            n,ep=4,0.1; N=1+(n+1+k)/((n-1)*(1-ep)); test(FN(n,N,np.exp(lb),ep))
