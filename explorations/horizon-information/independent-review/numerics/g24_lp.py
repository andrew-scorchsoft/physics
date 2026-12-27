"""G24 as linear programming.  For fixed radial metric h=-dT^2+a^2dX^2 the matching and trapping
conditions are LINEAR in R, so I solve for R directly on a Chebyshev grid instead of using
the manuscript's integrated family.
 (i) dimension of the solution space of the exact match; (ii) sharp width; (iii) smallest
uniform error eps that permits a trapped match, compared with Proposition 'bound'."""
import numpy as np
from numpy.polynomial import chebyshev as Ch
from scipy.optimize import linprog
from scipy.integrate import quad
def basis(n,x,lo,hi,der):
    s=2/(hi-lo); I=np.eye(n+1); c=np.array([Ch.chebder(I[i],der) if der else I[i] for i in range(n+1)]).T
    return Ch.chebval((x-lo)*s-1,c).T*s**der if c.shape[0]>0 else np.zeros((len(x),n+1))
def ops(a,ad,T0,T1,X0,X1,n=12,m=None):
    m=m or 2*n+5; th=(1-np.cos(np.pi*np.arange(m)/(m-1)))/2; T=T0+(T1-T0)*th; X=X0+(X1-X0)*th
    BT=[basis(n,T,T0,T1,d) for d in (0,1,2)]; BX=[basis(n,X,X0,X1,d) for d in (0,1,2)]
    K=lambda i,j:np.einsum('ti,xj->txij',BT[i],BX[j]).reshape(m*m,(n+1)**2)
    A=np.repeat(a(T),m)[:,None]; H=np.repeat(ad(T)/a(T),m)[:,None]
    return dict(R=K(0,0),RT=K(1,0),RXa=K(0,1)/A,nn=K(2,0),ns=(K(1,1)-H*K(0,1))/A,ss=K(0,2)/A**2-H*K(1,0),A=A,H=H,T=np.repeat(T,m)[:,None])
def feasible(o,Mnn,Mss,eps):
    R=o['R']; E=[(o['nn']-Mnn*R),o['ns'],(o['ss']-Mss*R)]; G=[o['RT']+o['RXa'],o['RT']-o['RXa'],-R]; h=[np.zeros(len(R))]*2+[-np.ones(len(R))]
    for e in E: G+=[e-eps*R,-e-eps*R]; h+=[np.zeros(len(R))]*2
    G=np.vstack(G); h=np.concatenate(h); r=linprog(np.zeros(R.shape[1]),A_ub=G,b_ub=h,bounds=(None,None),method='highs',options=dict(primal_feasibility_tolerance=1e-9)); return r.status==0
if __name__=='__main__':
    ex=np.exp
    o=ops(ex,ex,0.,1.,.3,1.3,n=14); S=np.linalg.svd(np.vstack([o['nn']-o['R'],o['ns'],o['ss']+o['R']]),compute_uv=False)
    print('exact match H=1,k=0: smallest singular values/largest',S[-5:]/S[0],'=> dimension 3 family')
    print('width test, 3-parameter family by LP (all A,B,X_c at once), max trapping margin t with |R|<=1')
    rng=np.random.default_rng(0)
    for Df in (1.0,1.9,1.99,1.999,2.0,2.001,2.05,3.):
        for dur in (.3,3.):
            T=np.linspace(-dur,0,41); X=np.linspace(-Df/2,Df/2,161)+.37; TT,XX=[q.ravel() for q in np.meshgrid(T,X)]; a=ex(TT)
            F=np.array([1/a-a*XX**2,a*XX,a]).T; FT=np.array([-1/a-a*XX**2,a*XX,a]).T; FX=np.array([-2*XX,1+0*XX,0*XX]).T
            G=np.vstack([np.c_[FT+FX,1+0*a],np.c_[FT-FX,1+0*a],np.c_[-F,1+0*a],np.c_[F,0*a]]); h=np.r_[np.zeros(3*len(a)),np.ones(len(a))]
            r=linprog([0,0,0,-1.],A_ub=G,b_ub=h,bounds=(None,None),method='highs'); print('  D_f H=%g duration %g  best margin %.3e'%(Df,dur,-r.fun),end='')
        print()
    print('minimum uniform error eps* for a trapped match (LP bisection) vs bound of Prop. bound')
    def bound(a,ad,Hd,T0,T1,L,k):
        H=lambda t:ad(t)/a(t); lhs=abs(quad(lambda t:Hd(t)-k/a(t)**2,T0,T1)[0]); c1=1/H(T0)+1/H(T1)+T1-T0+2/L*quad(lambda t:1/(a(t)*H(t)),T0,T1)[0]; c2=2*quad(lambda t:H(t)**-2,T0,T1)[0]
        return (-c1+np.sqrt(c1*c1+4*c2*lhs))/(2*c2)
    cases=[('a=T,k=0,1..2,L=1',lambda t:t,lambda t:1+0*t,lambda t:0*t,lambda t:-1/t**2,1.,2.,1.,0),
           ('a=T,k=0,1..2,L=4',lambda t:t,lambda t:1+0*t,lambda t:0*t,lambda t:-1/t**2,1.,2.,4.,0),
           ('a=T,k=1,1..2,L=1',lambda t:t,lambda t:1+0*t,lambda t:0*t,lambda t:-1/t**2,1.,2.,1.,1),
           ('a=T^(2/3),k=0,1..2,L=2',lambda t:t**(2/3),lambda t:2/3*t**(-1/3),lambda t:-2/9*t**(-4/3),lambda t:-2/3/t**2,1.,2.,2.,0),
           ('a=e^T,k=0,0..1,D_f=2.5 (de Sitter)',ex,ex,ex,lambda t:0*t,0.,1.,2.5/np.e,0)]
    for nm,a,ad,add,Hd,T0,T1,L,k in cases:
        res=[]
        for n in (5,7):
            o=ops(a,ad,T0,T1,0.,L,n=n,m=2*n+3); tt=o['T']; Mnn=add(tt)/a(tt); Mss=-((ad(tt)/a(tt))**2+k/a(tt)**2)
            lo,hi=0.,2.
            for _ in range(12):
                m=(lo+hi)/2; 
                if feasible(o,Mnn,Mss,m): hi=m
                else: lo=m
            res.append(hi)
        print('  %-36s eps* = %.4f (deg 5) %.4f (deg 7);  necessary bound eps >= %.4f'%(nm,*res,bound(a,ad,Hd,T0,T1,L,k)),flush=True)
    print('de Sitter reference (a=e^T, T in [0,1]) just past the critical width: eps* (upper estimate, deg 6)')
    for Df in (1.9,2.02,2.1,2.25):
        o=ops(ex,ex,0.,1.,0.,Df/np.e,n=6,m=15); lo,hi=0.,2.
        for _ in range(12):
            m=(lo+hi)/2; lo,hi=(lo,m) if feasible(o,1.,-1.,m) else (m,hi)
        print('  D_f H=%g eps* <= %.4f'%(Df,hi),flush=True)
