# axisymmetric about Sun-Saturn line. Source = Sun only; eps from averaged density incl. Sun+Saturn. perturbative correct solve
import numpy as np, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import erf
fits={'disc':(.661,1.79,-24.54),'ell':(.089,.47,-24.25)}
AU=1.496e13; Mg=1.989e33; rs=9.58; ms=2.857e-4
def lnrho(x,z,mode,D,planet,bg):
    R1=np.hypot(x,z); R2=np.hypot(x,z-rs); c=bg(R1)
    if mode=='ball':
        n=Mg/(4/3*np.pi*(D*AU)**3); sw=lambda R:.5*(1-np.tanh((R-D)/(.01*D)))
        rho=n*sw(R1)+planet*ms*n*sw(R2)+c; return np.log(rho)
    n=Mg/((2*np.pi)**1.5*(D*AU)**3)
    return np.log(n*np.exp(-R1**2/2/D**2)+planet*ms*n*np.exp(-R2**2/2/D**2)+c)
def solve(mode,D,f,planet,bg,nr=260,nt=120,rmax=None):
    e0,Q,lc=fits[f]; R_=20*D if mode=='gauss' else 4*D; rmax=rmax or 30*max(R_,30)
    # radial grid in ln r, refined
    l=np.linspace(np.log(.3),np.log(rmax),nr+1); rf=np.exp(l); rc=np.sqrt(rf[1:]*rf[:-1]); mu=np.linspace(-1,1,nt+1); mc=.5*(mu[1:]+mu[:-1])
    dv=lambda r,m:(1-e0)/(1+np.exp(np.clip(2*Q*(lnrho(r*np.sqrt(1-m*m),r*m,mode,D,planet,bg)-lc*np.log(10)),-600,600)))
    dr=dv(rf[:,None],mc[None]); dt=dv(rc[:,None],mu[None])   # 1-eps on faces
    dm=mu[1]-mu[0]; idx=lambda i,j:i*nt+j
    I=[];J=[];V=[];b=np.zeros(nr*nt)
    def add(i,j,v): I.append(i.ravel());J.append(j.ravel());V.append(v.ravel())
    ii,jj=np.meshgrid(np.arange(nr),np.arange(nt),indexing='ij'); n=idx(ii,jj)
    # radial faces interior: flux eps r^2 dphi1/dr dm
    a=(1-dr[1:-1])*rf[1:-1,None]**2*dm/(rc[1:]-rc[:-1])[:,None]
    add(n[:-1],n[:-1],-a);add(n[:-1],n[1:],a);add(n[1:],n[1:],-a);add(n[1:],n[:-1],a)
    # outer: phi1 -> decays 1/r : dphi/dr=-phi/r
    add(n[-1],n[-1],-(1-dr[-1])*rf[-1]*dm*np.ones(nt))
    # inner boundary: phi1 regular flux 0 (GM fixed)
    w=np.log(rf[1:]/rf[:-1])*0+(rf[1:]-rf[:-1])
    a=(1-dt[:,1:-1])*(1-mu[1:-1]**2)[None]/dm*w[:,None]
    add(n[:,:-1],n[:,:-1],-a);add(n[:,:-1],n[:,1:],a);add(n[:,1:],n[:,1:],-a);add(n[:,1:],n[:,:-1],a)
    # rhs: div(d * grad phi0), flux of phi0 =1*dm
    src=(dr[1:]-dr[:-1])*dm; src[0]+=0
    A=coo_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),shape=(nr*nt,)*2).tocsc()
    p=splu(A).solve(src.ravel()).reshape(nr,nt)
    # axis value extrapolate mu->1 ; Legendre l<=6 at given r
    out={}
    P=[np.polynomial.legendre.Legendre.basis(k) for k in range(9)]
    co=np.array([(p*P[k](mc)).sum(1)*dm*(2*k+1)/2 for k in range(9)]) # l x nr
    g=np.gradient(co,rc,axis=1)  # dphi_l/dr
    k=np.array([np.interp(rs,rc,g[q]) for q in range(9)])*rs**2
    return dict(l0=k[0],l1=k[1],l2p=k[2:].sum(),dSat=dv(np.array([rs]),np.array([1.]))[0],dopp=dv(np.array([rs]),np.array([-1.]))[0])
if __name__=='__main__':
    ism=6e-25
    bg=lambda r:np.where(r<100,1e-23*np.maximum(r,.2)**-1.3+1e-23/np.maximum(r,.2)**2+1e-25,ism)
    for f in fits:
      for mode,Ds in (('ball',(3,6,9,10,12,20,50,100,300,1000)),('gauss',(.5,1,1.5,2,3,5,10,30,100))):
        for D in Ds:
            o=[solve(mode,D,f,pl,bg) for pl in(0,1)]
            q=solve(mode,D,f,1,bg,nr=360,nt=160)
            print(f,mode,'D=%g'%D,'no planet: l0 %.1e l2+ %.1e | planet: l0 %.1e l1 %.1e l2+ %.1e (fine %.1e)'%(o[0]['l0'],o[0]['l2p'],o[1]['l0'],o[1]['l1'],o[1]['l2p'],q['l2p']))
