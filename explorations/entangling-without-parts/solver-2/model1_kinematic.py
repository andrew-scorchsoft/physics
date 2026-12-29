"""Model 1, method B (independent code). Same plaquette, Gauss's law NOT solved: matter occupations on four
vertices' labs x four Z_N links, full kinematic space; physical state found by projecting; dephasing via Schur
multiplication and Strang splitting. Checks Gauss's law is preserved and that negativity of kinematic factors
(lab matter + own link) : (rest) with interface links traced/dephased agrees with method A in Z_N."""
import numpy as np, itertools
from scipy.linalg import expm
from common import neg
N=4; c=lambda x:(x+N//2)%N-N//2
# basis (a,L,t,b,R,bB): matter a, links L,t,bot,R as Z_N values, matter b
basis=list(itertools.product(range(2),range(N),range(N),range(N),range(N),range(2)))
B=np.array(basis);a,L,t,bo,R,bb=B.T
# Gauss at each vertex, div E = rho with TL:+(a=0), BL:+(a=1), TR:-(b=0), BR:-(b=1)
G=[(t+L-(a==0))%N,(bo-L-(a==1))%N,(-t+R+(bb==0))%N,(-bo-R+(bb==1))%N]
phys=np.all(np.array(G)==0,axis=0);print("kinematic dim",len(B),"physical dim",phys.sum(),"(expect 4N=%d)"%(4*N))
def idx(v): 
    a,L,t,bo,R,b=v; return ((((a*N+L)*N+t)*N+bo)*N+R)*2+b
D=len(B)
# plaquette operator P: t+1, R+1, b-1, L-1
perm=np.array([idx((x[0],(x[1]-1)%N,(x[2]+1)%N,(x[3]-1)%N,(x[4]+1)%N,x[5])) for x in basis])
assert np.all(phys[perm]==phys), "plaquette leaves Gauss's law"
E=c(np.array([L,t,bo,R])).astype(float)
g2,K=1.,1.;HE=g2/2*(E**2).sum(0)
# exact exp of -K/2(P+P^dag) through its orbits: P^N=1 -> polynomial in P
def rotcoef(dt):
    k=2*np.pi*np.arange(N)/N;lam=np.exp(1j*K*dt*np.cos(k));return np.array([(lam*np.exp(1j*k*m)).mean() for m in range(N)])
def applyP(co,M):   # sum co_m P^m M, acting on first index
    out=np.zeros_like(M);cur=np.arange(D)
    for m in range(N):
        tmp=np.zeros_like(M);tmp[cur]=M;out+=co[m]*tmp;cur=perm[cur]
    return out
# restrict to block for speed but keep kinematic labels: work with full vectors only on support
sup=np.where(phys)[0]
def evolve(gi,go,T,ns):
    phi=np.array([.2,.6,.6,.2]);phi/=np.linalg.norm(phi)  # field amplitude on e=-1,0,1,2 (mod 4)
    psi=np.zeros(D,complex)
    for i in sup:
        e=basis[i][2];psi[i]=.5*phi[(e+1)%N]
    dt=T/ns;gam=np.array([go,gi,gi,go]);Es=E[:,sup]
    S=np.exp(-.5*dt*np.einsum('l,lij->ij',gam,(Es[:,:,None]-Es[:,None,:])**2))
    h=np.exp(-.5j*dt*HE[sup]);co=rotcoef(dt)
    Pm=np.zeros((len(sup),len(sup)),complex);pos={s:i for i,s in enumerate(sup)}
    cur=np.arange(D)
    for m in range(N):
        for s in sup: Pm[pos[cur[s]],pos[s]]+=co[m]
        cur=perm[cur]
    r=np.outer(psi[sup],psi[sup].conj());Sh=np.sqrt(S)*np.outer(h,h.conj())
    for _ in range(ns): r=Sh*(Pm@(Sh*r)@Pm.conj().T)
    return r
def factor_neg(r):
    """kinematic factors: A=(a,L), B=(b,R), interface (t,bo) dephased and read sector by sector"""
    tot=0
    for tt in range(N):
        for bt in range(N):
            m=np.zeros((2*N*2*N,)*2,complex);s=[i for i,k in enumerate(sup) if basis[k][2]==tt and basis[k][3]==bt]
            if not s: continue
            ix=[(basis[sup[i]][0]*N+basis[sup[i]][1])*2*N+(basis[sup[i]][5]*N+basis[sup[i]][4]) for i in s]
            m[np.ix_(ix,ix)]=r[np.ix_(s,s)];tot+=neg(m,2*N,2*N)
    return tot
if __name__=="__main__":
    import model1_reduced as A
    phi=np.array([.2,.6,.6,.2]);phi/=np.linalg.norm(phi);es=[-1,0,1,2]
    for gi,go,T in ((0,0,2),(.3,0,2),(0,.3,2),(.3,.3,2),(1,.1,3)):
        r=evolve(gi,go,T,4000);r2=A.run(1,1,0,es,gi,go,T,ring=True,phi=phi)
        print("gi=%g go=%g T=%g  kinematic %.7f   reduced %.7f"%(gi,go,T,factor_neg(r),A.negs(r2,4)[1]))
