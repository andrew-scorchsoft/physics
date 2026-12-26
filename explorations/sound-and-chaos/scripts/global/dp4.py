# General n family (standard quantisation when n>=4): global min of C0 over all profiles, DP with source-free UV: phi(b0)=0
import numpy as np, sys
from scipy.integrate import quad
class Fam:
    def __init__(s,n,z,ep):
        s.n,s.d,s.z=n,n+1,z; s.a=1-ep; s.bh=z**(1/(n-1)); s.c=2*np.sqrt(2*n*s.a/(n-1))
        xs,ws=np.polynomial.legendre.leggauss(40); s.xs=(xs+1)/2; s.ws=ws/2
        s.C0=1/s.I(s.bh); s.Q2=(n-1)*s.C0
        s.phh=s.c*(np.sqrt(1+z)-1)
    def q(s,B): return (np.exp(B)/(1+B))**s.a
    def I(s,b): return sum(w*b*(x*b)**s.n/((1+(x*b)**(s.n-1))*s.q((x*b)**(s.n-1))) for x,w in zip(s.xs,s.ws))
    def K(s,p): B=(1+p/s.c)**2-1; return s.q(B)/(1+B)**2
    def U(s,p):
        n,d=s.n,s.d; pp=np.maximum(p,0); B=(1+pp/s.c)**2-1; b=B**(1/(n-1)); q=s.q(B); u=(n-1)*s.a*B*B/(1+B); f=1-s.C0*s.I(b)
        Up=-n*(q*b**d*s.C0/(1+B)+(d-u)*q*q*f)-s.Q2*b**(2*n)*s.K(pp)/2
        return np.where(p>=0,Up,-n*d-(n-1)*p*p)
    def delta(s): B=s.z; return s.bh**s.d*s.C0/((1+B)*s.q(B))
def dp(F,pmin,pmax,b0rel,dt,h,pcap=60,prt=0.5,Xadd=None):
    n,d=F.n,F.d; bh=F.bh; ph=np.arange(round(pmin/h),round(pmax/h)+1)*h; N=len(ph); Nt=int(round(-np.log(b0rel)/dt)); dt=-np.log(b0rel)/Nt
    U,K=F.U(ph),F.K(ph); X=lambda b:U+F.Q2*b**(2*n)*K/2+(0 if Xadd is None else Xadd(ph))
    J=int(pcap*dt/h)+2; r=np.zeros(N); ed=np.exp(-d*dt); wt=(1-ed)/(d*n); kap=((1-ed*(1+d*dt))/(d*d*dt))/((1-ed)/d)
    X1=X(bh); i0_=np.argmin(abs(ph)); out=[]
    js=np.arange(-J,J+1); pen=np.exp(-(js*h)**2/(2*n*dt)); half=np.sqrt(pen)
    for k in range(Nt):
        b=bh*np.exp(-(k+1)*dt); X0=X(b); A=ed*r; M=np.full((2*J+1,N),-1e99)
        for jj,j in enumerate(js):
            i0,i1=max(0,-j),min(N,N-j)
            M[jj,i0:i1]=A[i0+j:i1+j]*pen[jj]-wt*(X0[i0:i1]*(1-kap)+X1[i0+j:i1+j]*kap)*half[jj]
        a=np.argmax(M,0); best=M[a,np.arange(N)]; ok=(a>0)&(a<2*J); I=np.where(ok)[0]; m=M[a[I]-1,I];p=M[a[I]+1,I];c=best[I];den=m-2*c+p
        g=(m>-1e90)&(p>-1e90)&(den<0); best[I[g]]=c[g]-(m[g]-p[g])**2/(8*den[g])
        r=np.maximum(best,0); X1=X0
        if (k+1)%int(round(prt/dt))==0:
            D=n-1; E=d*b**-d*(1+D*ph**2/(2*n)-r); lin=abs(ph)<0.7; Ew=np.where(lin,E,np.inf); im=np.argmin(Ew); B=b**(n-1); ps=F.c*(np.sqrt(1+B)-1); rs=F.q(B)**2*(1-F.C0*F.I(b))
            out.append((b/bh,Ew[im],ph[im],ps,np.interp(ps,ph,r)-rs,rs,np.interp(ps,ph,E)))
    return out
if __name__=='__main__':
    n=int(sys.argv[1]); ep,z=map(float,sys.argv[2:4]); wall=float(sys.argv[4]); h,dt=map(float,sys.argv[5:7])
    F=Fam(n,z,ep); d=n+1; bald=d*F.bh**-d+d*F.Q2*F.bh**(n-1)/(2*n*(n-1))
    dl=F.delta(); print('n',n,'ep',ep,'z',z,'vB2 %.5g'%(dl/(2*n)),'RN curve %.5g'%(d/(2*n+(n-1)*z)),'C0',F.C0,'bald',bald,'phi_h',F.phh)
    for o in dp(F,-1.5,F.phh*wall,0.05,dt,h): print('  b/bh %.3f minE %.5f at phi0 %.4f (sol %.4f) | r_DP-r_sol at sol %.2e (r_sol %.4f) E(sol pt) %.5f'%o)
