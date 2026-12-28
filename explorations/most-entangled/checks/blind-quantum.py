# (i) lattice test that the vacuum modular Hamiltonian of a radial mode is K=2pi int beta (1/2)(P^2+phi'^2+L phi^2/r^2), beta=(R^2-r^2)/2R
#     (first law dS=d<K>, which FAILS if K is replaced by Q=K+(pi/R)int phi^2);  (ii) conformal scalar identity;
# (iii) a unitary supported in the ball: d<K>=0, d<Q> != 0 -> total entropy changes at first order, either sign;
# (iv) best Gaussian gain sup[ S - <Q> ] - [vac] mode by mode for mode I.
import numpy as np, sympy as sp
from scipy.linalg import eigh
def chain(l,Nt):   # sites r=j, lattice spacing 1
    j=np.arange(1,Nt+1.); L=l*(l+1); M=np.zeros((Nt,Nt))
    # potential for u=r phi: sum 1/2[(u_{j+1}-u_j)^2 + L u^2/j^2]
    M[np.arange(Nt),np.arange(Nt)]=2+L/j**2; M[np.arange(Nt-1),np.arange(1,Nt)]=-1; M[np.arange(1,Nt),np.arange(Nt-1)]=-1
    w2,U=eigh(M); w=np.sqrt(w2); return j,(U/w)@U.T/2,(U*w)@U.T/2
def entropy(X,P):
    ev=np.linalg.eigvals(X@P).real; nu=np.sqrt(np.maximum(ev,.25)); nu=nu[nu>.5+1e-13]
    return np.sum((nu+.5)*np.log(nu+.5)-(nu-.5)*np.log(nu-.5))
def forms(l,n,j,extra):  # K = P.kp.P/.. + phi.kx.phi with edge at R=n+1/2
    R=n+.5; b=lambda r:(R*R-r*r)/(2*R); L=l*(l+1)
    kp=2*np.pi*np.diag(b(j[:n]))/2; kx=np.zeros((n,n))
    for i in range(n): kx[i,i]+=b(j[i])*L/j[i]**2
    for i in range(n-1):
        c=b(j[i]+.5); kx[i,i]+=c; kx[i+1,i+1]+=c; kx[i,i+1]-=c; kx[i+1,i]-=c
    kx[0,0]+=b(.5)                          # link to u_0=0
    kx=2*np.pi*kx/2
    if extra: kx=kx+np.pi/R*np.eye(n)
    return kp,kx
print('(i) lattice modular Hamiltonian (exact, 110 digits) against 2pi int beta H and against Q, on smooth profiles vanishing at the edge')
import mpmath as mp
mp.mp.dps=110
def exact_forms(l,n,Nt):
    L=l*(l+1); M=mp.zeros(Nt)
    for i in range(Nt):
        M[i,i]=2+mp.mpf(L)/(i+1)**2
        if i+1<Nt: M[i,i+1]=M[i+1,i]=-1
    E,U=mp.eigsy(M); w=[mp.sqrt(q) for q in E]
    X=mp.matrix(n); P=mp.matrix(n)
    for i in range(n):
        for k in range(n):
            X[i,k]=mp.fsum(U[i,q]*U[k,q]/w[q] for q in range(Nt))/2; P[i,k]=mp.fsum(U[i,q]*U[k,q]*w[q] for q in range(Nt))/2
    # K=P.a.P+u.b.u ; symplectic diagonalisation through X^(1/2)
    ex,Ux=mp.eigsy(X); sq=Ux*mp.diag([mp.sqrt(q) for q in ex])*Ux.T; si=Ux*mp.diag([1/mp.sqrt(q) for q in ex])*Ux.T
    n2,O=mp.eigsy(sq*P*sq); nu=[mp.sqrt(q) for q in n2]; eps=[mp.log((q+.5)/(q-.5)) for q in nu]
    A=sq*O; Bm=si*O       # u = A y / sqrt(nu)... mode forms: (eps/2)(y^2+p^2), y=nu^.5 * O^T X^-1/2 u, p = nu^-.5 O^T X^1/2 P
    kx=Bm*mp.diag([e*v/2 for e,v in zip(eps,nu)])*Bm.T; kp=A*mp.diag([e/v/2 for e,v in zip(eps,nu)])*A.T
    return np.array(kp.tolist(),float),np.array(kx.tolist(),float)
for l in (2,3):
    for n in (8,16):
        kp,kx=exact_forms(l,n,5*n); R=n+.5; j=np.arange(1,n+1); x=j/R
        f=x**(l+1)*(1-x*x)**3; g=x**(l+1)*(1-x*x)**3
        kc,xc=forms(l,n,j,0)[0],forms(l,n,j,0)[1]; xq=forms(l,n,j,1)[1]
        print('  l=%d n=%2d  u-part exact/K=%.4f exact/Q=%.4f ;  P-part exact/K=%.4f'%(l,n,f@kx@f/(f@xc@f),f@kx@f/(f@xq@f),g@kp@g/(g@kc@g)))
print('(ii) conformal scalar: 2pi int beta T00(improved) - K_radial, polynomial u, l=0,1,2: want  -(pi/3) u(R)^2 (edge term only)')
r,R=sp.symbols('r R',positive=True); b=(R**2-r**2)/(2*R)
for l in (0,1,2):
    L=l*(l+1); u=r**(l+1)*(1+3*r-2*r**2); ph=u/r
    can=sp.integrate(sp.expand(b*r**2*(sp.diff(ph,r)**2+L*ph**2/r**2)/2),(r,0,R))
    imp=-sp.Rational(1,6)*sp.integrate(sp.expand(b*sp.diff(r**2*sp.diff(ph**2,r),r)),(r,0,R))  # -(1/6) lap(phi^2), l=0 part of phi^2
    rad=sp.integrate(sp.expand(b*(sp.diff(u,r)**2+L*u**2/r**2)/2),(r,0,R))
    print('  l',l,sp.simplify((2*sp.pi*(can+imp-rad))/(u.subs(r,R)**2)),'| minimal T00 - K:',sp.simplify(2*sp.pi*(can-rad)/sp.integrate(sp.expand(u**2),(r,0,R))))
print('(iii) local squeezer exp(i e O), O=phi(f)P(f)+h.c., supp f inside the ball')
for l in (2,):
    for n in (40,80,160):
        Nt=6*n; j,X,P=chain(l,Nt); R=n+.5; x=j/R
        f=np.where(abs(x-.6)<.3,np.exp(-1/np.maximum(1e-12,1-((x-.6)/.3)**2)),0.); f/=np.sqrt(f@f)
        F=np.outer(f,f)[:n,:n]; Xa,Pa=X[:n,:n],P[:n,:n]
        dX=F@Xa+Xa@F; dP=-(F@Pa+Pa@F)          # first order in (2e): u->(1+eF)u, P->(1-eF)P
        kp,kx=forms(l,n,j,0); dK=np.sum(kx*dX)+np.sum(kp*dP); dex=np.pi/R*np.trace(dX)
        print('  n=%d  d<K>/e=%.5f (terms %.3f %.3f)   d<Q-K>/e=%.5f'%(n,dK,np.sum(kx*dX),np.sum(kp*dP),dex))
print('(iv) best gain per (l,m), mode I: G_l = <Q-K>_vac + log(Tr e^-Q/Tr e^-K)')
from scipy.linalg import eigvalsh_tridiagonal
def gain(l,ds=.02,qm=40.):   # tortoise q, r=tanh(q/2): K=2pi (1/2)int dq[Pi^2+u_q^2+beta^2 L/r^2 u^2], Q adds 2pi(1/2) int beta u^2
    L=l*(l+1); n=int(qm/ds); q=(np.arange(n)+1)*ds; r_=np.tanh(q/2); be=(1-r_**2)/2
    def lz(lam):
        w=np.sqrt(eigvalsh_tridiagonal(2/ds**2+be**2*L/r_**2+lam*be,-np.ones(n-1)/ds**2)); return -np.sum(np.pi*w+np.log1p(-np.exp(-2*np.pi*w)))
    h=.05; d=(8*(lz(h)-lz(-h))-(lz(2*h)-lz(-2*h)))/(12*h)
    return lz(1)-lz(0)-d
for l in (2,3,4,6,8,12,16,24):
    o=[gain(l,ds,sm) for ds,sm in ((.02,30.),(.02,60.),(.02,120.),(.01,60.))]
    g=2*o[2]-o[1]      # box error ~1/qmax
    print('  l=%2d gain: box 30/60/120: %.6f %.6f %.6f  half step(60) %.6f  extrap %.5f   l^2*gain=%.4f'%(l,*o,g,l*l*g))
print('(v) the same local squeezer at finite e, magnetic-parity (l=2) mode: dS_tot=-d<Q> exactly, since the ball entropy cannot change')
for c,wd in ((.6,.35),(.75,.24),(.5,.45)):
    res=[]
    for n in (80,160):
        j,X,P=chain(2,6*n); R=n+.5; x=j/R; y=(x-c)/wd
        f=np.where(abs(y)<1,np.exp(-1/np.maximum(1e-12,1-y**2)),0.); f/=np.sqrt(f@f); F=np.outer(f,f)[:n,:n]
        Xa,Pa=X[:n,:n],P[:n,:n]; kp,kx=forms(2,n,j,1)
        def dQ(e):
            A=np.eye(n)+(np.exp(e)-1)*F; B=np.eye(n)+(np.exp(-e)-1)*F
            return np.sum(kx*(A@Xa@A-Xa))+np.sum(kp*(B@Pa@B-Pa))
        es=np.linspace(-.12,.04,161); q=[dQ(e) for e in es]; k=int(np.argmin(q)); res.append((es[k],-q[k],-dQ(.02)))
    print('  bump centre %.2f width %.2f: best e=%.3f dS_tot=+%.6f nats (n=80), +%.6f (n=160); at e=+0.02 dS_tot=%.5f'%(c,wd,res[1][0],res[0][1],res[1][1],res[1][2]))
