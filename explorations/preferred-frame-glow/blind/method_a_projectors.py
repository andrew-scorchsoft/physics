"""Method A: spectral representation + spin projectors + quadrature, preferred-frame kernel (C1) of 2605.05375v2.
Conventions: signature (-,+,+,+), hbar=c=1, kappa=8 pi G, alpha beta dimensionless. H_{mn} couples as (1/2) H_{mn} T^{mn}.
<HH>(p) = <hh>_OM + kappa^2 D2^{-1}.  Rate = (1/4) int d^4p/(2pi)^4 <HH>_{mnrs} W^{mnrs}, W=<0|TT|0> Wightman."""
import numpy as np
from numpy.polynomial.legendre import leggauss
eta=np.diag([-1.,1,1,1]); pi=np.pi
def D2inv(al,be,c1):                         # (C1), all indices up
    I=.5*(np.einsum('mr,ns->mnrs',eta,eta)+np.einsum('ms,nr->mnrs',eta,eta))
    n=np.array([1.,0,0,0]); h=eta+np.outer(n,n)
    V=.25*(np.einsum('m,nr,s->mnrs',n,h,n)+np.einsum('n,mr,s->mnrs',n,h,n)+np.einsum('m,ns,r->mnrs',n,h,n)+np.einsum('n,ms,r->mnrs',n,h,n))
    return al*I-be*np.einsum('mn,rs->mnrs',eta,eta)+2*al*(1+c1)*V
def basis(w,k):                              # orthonormal (in eta:eta) transverse symmetric tensors, INDICES DOWN, k along z, w>k
    s=w*w-k*k; N=np.array([-k,0,0,w])/np.sqrt(s)   # N.p=0 with p_mu=(-w,0,0,k); N^2=1
    ex=np.array([0,1.,0,0]); ey=np.array([0,0,1.,0]); S=lambda a,b:(np.outer(a,b)+np.outer(b,a))/np.sqrt(2)
    O=np.outer
    tr=(O(ex,ex)+O(ey,ey)+O(N,N))/np.sqrt(3)
    return [S(ex,ey),(O(ex,ex)-O(ey,ey))/np.sqrt(2),S(ex,N),S(ey,N),(2*O(N,N)-O(ex,ex)-O(ey,ey))/np.sqrt(6),tr],s
def M(w,k,al,be,c1):
    b,s=basis(w,k); D=D2inv(al,be,c1)
    return np.array([[np.einsum('mn,mnrs,rs',x,D,y) for y in b] for x in b]),s
def noise(w,k,al,be,c1,kap):                 # returns <HH> in transverse basis, split
    m,s=M(w,k,al,be,c1); Ei=np.diag([2/s]*5+[-1/s])   # E = linear Einstein operator = (p^2/2)(P2-2P0s)
    return Ei@np.linalg.inv(m)@Ei, kap**2*m
def Wphoton(s): return np.diag([s*s/(40*pi)]*5+[0.])
def Wscalar(m,xi):
    def f(s):
        if s<=4*m*m: return np.zeros((6,6))
        v=np.sqrt(1-4*m*m/s)
        return np.diag([s*s*v**5/(480*pi)]*5+[(s*(1-6*xi)+2*m*m)**2*v/(48*pi)])
    return f
def rates(W,al,be,c1,kap,L,smin=0.,n=40):
    """pair energy w<L.  returns Gamma_h,Gamma_dec,P_h,P_dec"""
    x,g=leggauss(n); out=np.zeros(4); w0=np.sqrt(smin)
    for xi,gi in zip(x,g):
        w=w0+(L-w0)*(xi+1)/2; jw=(L-w0)/2*gi; kmax=np.sqrt(w*w-smin)
        for xj,gj in zip(x,g):
            th=(xj+1)*pi/4; k=kmax*np.sin(th); jk=kmax*np.cos(th)*pi/4*gj
            Nh,Nd=noise(w,k,al,be,c1,kap); w4=.25*4*pi*k*k*jw*jk/(2*pi)**4; ww=W(w*w-k*k)
            a,b=w4*np.sum(ww*Nh),w4*np.sum(ww*Nd); out+=[a,b,a*w,b*w]
    return out
def Jh(c1,r):                                # r=beta/alpha
    x,g=leggauss(200); x=(x+1)/2; g=g/2; q=2*(1+c1)*x*x/(1-x*x)**2
    uu=(1-3*r+q/3)/((1-3*r)+q*(1-2*r))
    return np.sum(g*x*x*(2+2*(1-x*x)/(1+c1*x*x)+uu))
def analytic(al,be,c1,kap,L):
    A=1/(40*pi); J=Jh(c1,be/al)
    return np.array([A*L**4*J/(16*pi**3*al),kap**2*A*al*(2+c1)*L**8/(336*pi**3),A*L**5*J/(20*pi**3*al),kap**2*A*al*(2+c1)*L**9/(378*pi**3)])
if __name__=='__main__':
    # check 1: covariant limit c1=-1 gives P2 trace 5 alpha, 0s eigenvalue alpha-3beta
    print('covariant limit eig',np.round(np.linalg.eigvalsh(M(1.7,.9,2.,.3,-1)[0]),10),'expect 2 x5, 1.1')
    # check 2: paper's (C7)/(C8) scalar two-point function from my matrices, via Phi,psi sources
    al,be,c1=2.,.3,.7; w,k=1.7,.9; p2=k*k-w*w
    # linear Einstein tensor for scalars (Newtonian gauge h00=2Phi, hij=2psi dij), derived from explicit curvature operator
    P=np.array([-w,0,0,k]);
    def G(h):
        pu=eta@P; hu=eta@h; t=np.trace(hu); hp=h@pu; R=.5*(-(np.outer(P,hp)+np.outer(hp,P))+np.outer(P,P)*t+p2*h)
        return R-.5*eta*np.trace(eta@R)
    a=G(np.diag([2.,0,0,0])); b=G(np.diag([0,2.,2,2])); D=D2inv(al,be,c1)
    K=np.array([[np.einsum('mn,mnrs,rs',x,D,y) for y in (a,b)] for x in (a,b)]); C=np.linalg.inv(K)
    Lam=4*al*(al-3*be)/(al-2*be)*p2**2+8*al*(1+c1)*w*w*k*k; T=(-2*(al-3*be)*w*w+(al-4*be)*k*k)/((al-2*be)*k*k)
    print('mine <PhiPhi>,<Phipsi>,<psipsi>',C[0,0],C[0,1],C[1,1]); print('paper                       ',T*T/Lam+1/(2*(al-2*be)*k**4),T/Lam,1/Lam)
    # check 3: E eigenvalues
    bb,s=basis(w,k); print('E on P2, P0s (x2/p2):',[round(float(np.einsum('mn,ma,nb,ab',G(x),eta,eta,x)*2/p2),8) for x in bb],'expect 1x5,-2')
    print('\nphotons, L=1,kap=1: numeric vs closed form [Gh,Gd,Ph,Pd]')
    for al,be,c1 in [(1,0,-1),(1,0,0),(1,.2,1),(2,-3,10),(1,-1e3,1e3)]:
        print(al,be,c1,'J=%.5f'%Jh(c1,be/al),rates(Wphoton,al,be,c1,1.,1.),analytic(al,be,c1,1.,1.))
    print('\ncutoff scaling:',[rates(Wphoton,1,.2,1,1.,L)[:2]/rates(Wphoton,1,.2,1,1.,L/2)[:2] for L in (2,4)],'expect 16,256')
    print('\nmassive minimal scalar m=1, al=1,be=.2,c1=1: L, Gh,Gd, ratio to previous')
    pr=None
    for L in (1.9,2.5,4,8,16,32,64,128):
        r=rates(Wscalar(1.,0.),1,.2,1,1.,L,smin=4.) if L>2 else np.zeros(4)
        print(L,r[:2],None if pr is None or pr[0]==0 else r[:2]/pr[:2]); pr=r
