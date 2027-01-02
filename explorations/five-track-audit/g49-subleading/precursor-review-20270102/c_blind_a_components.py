"""6d explicit component state sum. Conventions: eta=diag(-,+,+,+,+,+), eps_{012345}=+1 (lower), E=1 => s=4.
Never uses the expected total: every state is normalised by <X|T_mn|X>=2 l_m l_n, amplitude = <X X'|T_uu|0>."""
import numpy as np, itertools, math
eta=np.diag([-1.,1,1,1,1,1])
def perm_sign(p):
    s=1
    for i in range(len(p)):
        for j in range(i): s*= -1 if p[j]>p[i] else 1
    return s
EPS=np.zeros((6,)*6)
for p in itertools.permutations(range(6)): EPS[p]=perm_sign(p)
e=np.eye(6)
up=lambda T: np.einsum('abc,ad,be,cf->def',T,eta,eta,eta)
star=lambda H: np.einsum('abcdef,def->abc',EPS,up(H))/6   # (*H)_abc
def w3(a,b,c):
    a,b,c=[eta@x for x in (a,b,c)]  # lower
    return sum(perm_sign(p)*np.einsum('a,b,c->abc',*[(a,b,c)[i] for i in p]) for p in itertools.permutations(range(3)))
u=e[2]+1j*e[3]; v=e[2]-1j*e[3]; p1=e[0]+e[1]; p2=e[0]-e[1]
H1=w3(p1,u,e[4]-1j*e[5])/2**.5; H2=w3(p2,u,e[4]+1j*e[5])/2**.5
for n,H in(('H1',H1),('H2',H2)):
    S=star(H); i=np.argmax(abs(H)); print(n,'*H/H =',S.flat[i]/H.flat[i],'resid',abs(S-S.flat[i]/H.flat[i]*H).max(), ' dH: p^H=0, p.H max', abs(np.einsum('a,abc->bc',(p1 if n=='H1' else p2),H)).max())
def bil(A,B): # A_mab B_n^ab + 1<->2
    Bu=np.einsum('nab,ac,bd->ncd',B,eta,eta); t=np.einsum('mab,nab->mn',A,Bu); return t+t.T
K=bil(H1,H2); ul=eta@u
print('K = kappa u u, kappa =',K[2,2],' resid',abs(K-K[2,2]*np.outer(ul,ul)).max())
# ---- gamma matrices 6d (8x8)
s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]]);s3=np.diag([1.+0j,-1]);I=np.eye(2)
k3=lambda a,b,c:np.kron(np.kron(a,b),c)
G=[1j*k3(s1,I,I),k3(s2,I,I),k3(s3,s1,I),k3(s3,s2,I),k3(s3,s3,s1),k3(s3,s3,s2)] # upper index
for i in range(6):
    for j in range(6): assert abs(G[i]@G[j]+G[j]@G[i]-2*np.linalg.inv(eta)[i,j]*np.eye(8)).max()<1e-12
G7=np.linalg.multi_dot(G); 
c=(G7@G7)[0,0]; G7=G7/np.sqrt(c+0j)
sl=lambda p: sum((eta@p)[i]*G[i] for i in range(6))
B0=G[0]
def null(A,tol=1e-9):
    U,S,Vh=np.linalg.svd(A); return Vh[S<tol].conj().T if (S<tol).any() else Vh[:0].T
def spinors(p): # chiral on-shell, pslash w=0 ; norm u^dag u =2p0
    A=np.vstack([sl(p),G7-np.eye(8)]); N=null(A); assert N.shape[1]==2; return N*np.sqrt(2*p[0])
def tensors(p): # on-shell self-dual polarisations, *H=+H (same as externals), three states
    n=p[1:]/p[0]; Q=np.linalg.svd(n[None,:])[2][1:]; E=[np.r_[0,q] for q in Q]
    tw=[w3(p+0j,E[i],E[j]) for i,j in itertools.combinations(range(4),2)]
    M=np.array([(star(t)-SG*t).ravel() for t in tw]).T
    U,S,Vh=np.linalg.svd(M); N=Vh[3:].conj().T; assert S[3]<1e-9 and S[2]>1e-3
    return [sum(N[k,a]*tw[k] for k in range(6)) for a in range(3)]
SG=(star(H1).flat[np.argmax(abs(H1))]/H1.flat[np.argmax(abs(H1))]).real
def sectors(l,lp,a,b):
    """sum over ordered two-particle states |<l l'|T_aa|0>|^2-type: <0|T_bb|ll'><ll'|T_aa|0>, b=conj(a)"""
    la,lpa=a@eta@l,a@eta@lp
    # scalar: outgoing wave e^{-ipx}: d_a phi d_a phi -> 2*(-i)(-i) l l'
    sc=-2*la*lpa; S=abs(sc)**2
    # Weyl fermion T_aa=(i/2) psibar G_a <->d_a psi; <p(l) pbar(l')| = ubar(l) G_a w(l') (l-l')_a/2 ; forward ubar G_a u l_a=2 l_a l_a
    U,W=spinors(l),spinors(lp); Ga=sl(a)
    f=U.conj().T@B0@Ga@W*(la-lpa)/2; F=(abs(f)**2).sum()
    fn=(U.conj().T@B0@Ga@U)  # forward check
    chkF=abs(abs(fn)-2*abs(la)*np.eye(2)).max() if abs(la)>1e-9 else 0
    # tensors: T_mn = g * bil(H,H')/..., g fixed by forward <X|T|X>=2ll
    Hs,Hps=tensors(l),tensors(lp)
    def nrm(Hl,p):
        gram=np.array([[bil(x.conj(),y)[0,0]/(2*p[0]**2) for y in Hl] for x in Hl]); 
        ch=np.array([[abs(bil(x.conj(),y)-2*np.outer(eta@p,eta@p)*gram[i,j]).max() for j,y in enumerate(Hl)] for i,x in enumerate(Hl)]).max(); assert ch<1e-9
        w,V=np.linalg.eigh(gram); assert w.min()>0   # positive energy
        return [sum(V[k,i]*Hl[k] for k in range(3))/np.sqrt(w[i]) for i in range(3)]
    Hs,Hps=nrm(Hs,l),nrm(Hps,lp)
    T=sum(abs(a@bil(x.conj(),y.conj())@a)**2 for x in Hs for y in Hps)
    return np.array([5*S,2*2*F,T]),S,chkF   # 2 Weyl, each (p,pbar)+(pbar,p)
rng=np.random.default_rng(1)
print('\n random directions: sectors/ (4 *1), predicted in t=beta^2 sin^2 th')
for _ in range(6):
    n=rng.normal(size=5); n/=np.linalg.norm(n); l=np.r_[1,n]; lp=np.r_[1,-n]; t=n[1]**2+n[2]**2
    X,S,ch=sectors(l,lp,u,v); X=X/4
    print('t=%.4f'%t,X.round(8),'sum',X.sum().round(8),'| 5t^2,8t(2-t),16-16t+3t^2:',np.round([5*t*t,8*t*(2-t),16-16*t+3*t*t],8),'fwd',round(ch,10))
# angular averages at fixed beta (unit: one massless real scalar average = 4*8/15)
x,wx=np.polynomial.legendre.leggauss(12)
for b in (0.,.3,.6,.9,1.):
    tot=0
    for xi,wi in zip(x,wx):
        st=np.sqrt(1-xi*xi); m=np.sqrt(1-b*b); n=np.array([b*xi,b*st*.6,b*st*.8,m*.28,m*.96])
        tot=tot+wi/2*sectors(np.r_[1,n],np.r_[1,-n],u,v)[0]
    tot/=4*8/15
    print('beta',b,tot.round(7),'sum',tot.sum().round(7),'pred',np.round([5*b**4,20*b**2-8*b**4,30-20*b**2+3*b**4],7))
