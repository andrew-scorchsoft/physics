"""Route A signs on a periodic cubic lattice. h_ii, pi_ii on sites, h_ij, pi_ij on faces, P_i on links.
Part 1: real-space matrices, dense solve of the constrained stationary problem (L=6) against the Fourier formula.
Part 2: distance laws on L=96 by Fourier sum. Part 3: is the vacuum the lowest state? About a minute."""
import numpy as np, scipy.sparse as ss, scipy.sparse.linalg as sla
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]; W=np.array([1,1,1,2,2,2.])
idx={(0,0):0,(1,1):1,(2,2):2,(0,1):3,(1,0):3,(0,2):4,(2,0):4,(1,2):5,(2,1):5}
eps=np.zeros((3,3,3))
for a,b,c in((0,1,2),(1,2,0),(2,0,1)): eps[a,b,c]=1; eps[a,c,b]=-1

def ops(L):
    I=ss.identity(L,format='csr'); S=ss.csr_matrix((np.ones(L),(np.arange(L),(np.arange(L)+1)%L)),shape=(L,L))
    sh=[ss.kron(ss.kron(S,I),I),ss.kron(ss.kron(I,S),I),ss.kron(ss.kron(I,I),S)]
    J=ss.identity(L**3); return [(s-J).tocsr() for s in sh],[(J-s.T).tocsr() for s in sh]   # forward, backward
def diff(Dp,Dm,off,a):   # derivative along a from a location with half-offsets off; returns operator and new offsets
    o=list(off); D=Dm[a] if o[a] else Dp[a]; o[a]^=1; return D,tuple(o)
def loc(i,j): o=[0,0,0]; o[i]^=1; o[j]^=1; return tuple(o)
def build(L):
    Dp,Dm=ops(L); n=L**3; Z=ss.csr_matrix((n,n))
    div=[[Z]*6 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            D,_=diff(Dp,Dm,loc(i,j),j); div[i][idx[i,j]]=div[i][idx[i,j]]+D
    inc=[[Z]*6 for _ in range(6)]
    for r,(i,j) in enumerate(pairs):
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    for d in range(3):
                        e=eps[i,a,b]*eps[j,c,d]
                        if e:
                            D1,o=diff(Dp,Dm,loc(b,d),a); D2,o=diff(Dp,Dm,o,c); inc[r][idx[b,d]]=inc[r][idx[b,d]]+e*(D2@D1)
    div=ss.bmat(div,format='csr'); inc=ss.bmat(inc,format='csr')
    dd=ss.hstack([diff(Dp,Dm,(1 if i==0 else 0,1 if i==1 else 0,1 if i==2 else 0),i)[0] for i in range(3)]).tocsr()@div
    tr=ss.hstack([ss.identity(n)]*3+[Z]*3).tocsr(); lap=sum(Dm[a]@Dp[a] for a in range(3))
    return dict(div=div,inc=inc,dd=dd,tr=tr,C=(dd-lap@tr).tocsr(),W=ss.kron(ss.diags(W),ss.identity(n)).tocsr(),Dp=Dp,Dm=Dm,lap=lap)
def stat(H,D,rho):       # stationary value of x.H.x/2 with D x = rho
    H=H.toarray();D=D.toarray();m=len(D);K=np.block([[H,D.T],[D,np.zeros((m,m))]])
    x=np.linalg.lstsq(K,np.r_[np.zeros(len(H)),rho],rcond=1e-11)[0][:len(H)]
    return x@H@x/2,abs(D@x-rho).max()

# ---- sources
def site(L,p): f=np.zeros((L,)*3); f[p]=1; return f
def spin(L,z):           # unit circulation round one xy plaquette at height z: a lump with S_z>0
    P=np.zeros((3,L,L,L)); P[0,0,0,z]+=1; P[1,1,0,z]+=1; P[0,0,1,z]-=1; P[1,0,0,z]-=1; return P
# ---- Fourier formulas, q_a = 2 sin(k_a/2) (half-shift phases kept by using e^{ik}-1)
def four(L):
    k=2*np.pi*np.fft.fftfreq(L); g=np.array(np.meshgrid(k,k,k,indexing='ij')); d=np.exp(1j*g)-1; q2=(abs(d)**2).sum(0)
    inv=np.where(q2>1e-12,1/np.where(q2>1e-12,q2,1),0); return d,q2,inv
def F(x): return np.fft.fftn(x,axes=(-3,-2,-1))
def Evec(P,A,B,fo):
    d,q2,inv=fo; p=F(P); L=P.shape[-1]; l2=abs((d.conj()*p*np.array([1,1,1])[:,None,None,None]).sum(0))**2*inv  # div on links: backward = -conj(d)
    t2=(abs(p)**2).sum(0)-l2; cL=(A+3*B)/(A+2*B)
    return ((A*t2+A/2*cL*l2)*inv).sum()/L**3
def Escal(rho,g,n,fo): d,q2,inv=fo; return .5*g*(abs(F(rho))**2*inv**n).sum()/rho.shape[-1]**3

def part1(L=6):
    m=build(L); n=L**3; fo=four(L); A,v=1.,1.; W3=m['W']; t=m['tr']
    print("Part 1. L=6: real-space solve | Fourier formula | constraint residual")
    r1=site(L,(0,0,0));r2=site(L,(0,0,2)); rho=r1+r2-2/n
    # electrodynamics
    E,res=stat(ss.identity(3*n),ss.hstack(m['Dm']),rho.ravel()); print(f"  Gauss law, two like charges      {E:.9f} {Escal(rho,1,1,fo):.9f} {res:.0e}")
    P=spin(L,0)+spin(L,2)
    for B in(-.3,0,1,50):
        E,res=stat(A*W3+B*t.T@t,m['div'],P.ravel()); print(f"  vector constraint, spins, B={B:<5}  {E:.9f} {Evec(P,A,B,fo):.9f} {res:.0e}")
        Q=np.zeros((3,L,L,L));Q[2]=rho; E,res=stat(A*W3+B*t.T@t,m['div'],Q.ravel()); print(f"  vector constraint, P_z pair, B={B:<4} {E:.9f} {Evec(Q,A,B,fo):.9f} {res:.0e}")
        E,res=stat(A*W3+B*t.T@t,m['dd'],rho.ravel()); print(f"  dd pi=rho, two like charges      {E:.9f} {Escal(rho,(A+3*B)/(A+2*B),2,fo):.9f} {res:.0e}")
    V=v*(W3@m['inc']); print('  V symmetric to',abs(V-V.T).max())  # energy h.V.h/2 = -v q^2 det(h_perp)
    print("  symmetry checks: |V h_gauge| =",abs(V@W3.power(-1)@m['div'].T@np.random.default_rng(0).normal(size=3*n)).max().round(12))
    E,res=stat(V,m['C'],rho.ravel()); print(f"  curvature constraint, two masses {E:.9f} {Escal(rho,-v/2,1,fo):.9f} {res:.0e}   (negative: attraction)")
    R=m['inc']; E,res=stat(R.T@W3@R,m['C'],rho.ravel()); print(f"  same with H=g/2 R_ij^2: {E:.9f}; contact value rho.rho/4 = {(rho**2).sum()/4:.9f}")
    P=spin(L,0)+spin(L,2); E,res=stat(A*W3-A/2*t.T@t,m['div'],P.ravel()); print(f"  Einstein trace B=-A/2, spins     {E:.9f} {Evec(P,A,0.,fo):.9f} {res:.0e}")

def part2(L=96):
    fo=four(L); print(f"Part 2. L={L}: interaction energy times its expected power (continuum value in brackets)")
    pair=lambda f,mk,r,s: f(mk(0)+s*mk(r))-f(mk(0))-f(mk(r))
    ms=lambda z:site(L,(0,0,z))
    ec=lambda r:(pair(lambda x:Escal(x,1,1,fo),ms,r,1),)
    d,q2,inv=fo
    cur=lambda J:-.5*((abs(F(J))**2).sum(0)*inv).sum()/L**3
    def pz(z): Q=np.zeros((3,L,L,L)); Q[2,0,0,z]=1; return Q
    def px(z): Q=np.zeros((3,L,L,L)); Q[0,0,0,z]=1; return Q
    sp=lambda z:spin(L,z)
    for r in(6,10,14):
        bg=2*np.pi*r*r/3/L**3            # neutralising background, continuum
        c0=2.837297/L                      # cubic-lattice constant
        print(f"  r={r:2d} EM charges 4pi r E={4*np.pi*r*(pair(lambda x:Escal(x,1,1,fo),ms,r,1)+(c0-bg)/(4*np.pi)):.4f} [1];"
              f" EM parallel current loops 2pi r^3 E={2*np.pi*r**3*pair(cur,sp,r,1):.4f} [-1], antiparallel {2*np.pi*r**3*pair(cur,sp,r,-1):.4f}")
        s=[pair(lambda x:Evec(x,1,B,fo),sp,r,1)*np.pi*r**3 for B in(-.3,0,50)]; an=pair(lambda x:Evec(x,1,0,fo),sp,r,-1)*np.pi*r**3
        print(f"       spins (vector constraint, A=1): pi r^3 E parallel, B=-0.3,0,50: {s[0]:.4f} {s[1]:.4f} {s[2]:.4f} [1], antiparallel {an:.4f} [-1]")
    # ratio of head-on to side-by-side momenta, from differences r=8,16 to cancel the zero mode
    for B in(-1/3,0,1,1e6):
        c=(1+3*B)/(1+2*B); f=lambda x:Evec(x,1,B,fo); g=[pair(f,m,8,1)-pair(f,m,16,1) for m in(pz,px)]
        print(f"  momenta along/across the line, B={B:9.3f}: c_L={c:.3f}, across:along={g[1]/g[0]:.3f}, continuum (2+c):4={(2+c)/4:.3f}")

def part3():
    print("Part 3. lowest eigenvalue of V+U C^2 (v=U=1). Predicted: 2q^4-q^2, negative for q^2<1/2, first at L=9")
    for L in(6,8,9,10):
        m=build(L); W3=m['W']; w=ss.diags(1/np.sqrt(W3.diagonal())); V=W3@m['inc']+m['C'].T@m['C']
        M=(w@V@w).tocsr(); e=np.linalg.eigvalsh(M.toarray())[0] if L<9 else sla.eigsh(M,k=1,which='SA',tol=1e-8,ncv=60,return_eigenvectors=False)[0]
        q2=4*np.sin(np.pi/L)**2; print(f"  L={L:2d}  lowest={e:+.6f}   single-wave prediction {min(0,2*q2**2-q2):+.6f}")
if __name__=="__main__": part1(); part2(); part3()
