from flow import *
def cs_ident(M,ph,Q=0.,N=6000,tc=None):
    """n cs^2 = 1+min E/(n C0), FE in t; also E on the two-piece trial and sign count on zeta(0)=0"""
    n=M['n'];d=n+1;o=shoot(M,ph,Q,dense=True)
    S=o['S'];tc=tc or -9./(d-2*M['s']);q0=o['q0'];tm=max(tc,o['tend']+.01)
    t=np.concatenate([np.linspace(tm,-.5,N//2),-np.geomspace(.5,1e-6,N//2)[1:]])
    f=lambda t:S.sol(t)
    def GG(t):
        p,e,h,l,C,z,zt=f(t);u=e*e/(2*n);w=Q*Q*np.exp((n-1)*t-l)*np.vectorize(M['K'][0])(p)/C
        return C*q0*(n-1+u+w),e,h,l,C*q0,u,w,z
    G,e,h,l,C,u,w,z=GG(t);mid=(t[1:]+t[:-1])/2;_,em,hm,lm,*r=GG(mid);dt=np.diff(t)
    kin=hm*q0*np.exp(-lm-d*mid)*em**2/dt;pot=-n*np.diff(G)
    D=np.zeros(len(t));D[:-1]+=pot/3+kin;D[1:]+=pot/3+kin;O=pot/6-kin
    from scipy.linalg import solve_banded
    m=len(t)-1;ab=np.zeros((3,m));ab[1]=D[1:];ab[0,1:]=O[1:];ab[2,:-1]=O[1:]
    rh=np.zeros(m);rh[0]=-O[0];x=solve_banded((1,1),ab,rh);E=D[0]+O[0]*x[0]-n*(G[0]-(n-1)*o['C0'])
    piv=ab[1,0];neg=int(piv<0)
    for i in range(1,m):
        piv=ab[1,i]-ab[0,i]**2/piv;neg+=piv<0
    return dict(E=E,cs2=(1+E/(n*o['C0']))/n,neg=neg,o=o)
