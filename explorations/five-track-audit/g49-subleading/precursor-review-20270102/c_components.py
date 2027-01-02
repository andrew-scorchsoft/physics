"""Independent component check of the M5 mixed-cut state sum (no superspace).

1. H1,H2 fixture: self-duality and K=-8uu, by full index sums.
2. Sector weights from explicit 4D massive free fields (complex scalar, Dirac
   spinor, complex Proca vector), i.e. sum over states |<l l'|T_uu|0>|^2.
   This is a norm because v=conj(u); every sector must be >=0.  Nothing about
   Grassmann variables or crossing phases is used.
3. The same with 6D chiral tensors and chiral spinors at generic KK momentum.
4. The H1 H2 -> tensor tensor amplitude from L4 = T_mn T^mn/12 (fixed by DBI),
   compared with (1/2) K-type stress insertion and with the HSW determinant.
Exit status is nonzero on failure.
"""
import itertools as it, numpy as np
rng=np.random.default_rng(11)
TOL=1e-9
def close(a,b,msg,tol=TOL):
    a=np.asarray(a);b=np.asarray(b)
    assert np.max(np.abs(a-b))<=tol*max(1,np.max(np.abs(b))),msg
g6=np.diag([-1.,1,1,1,1,1]); E=np.eye(6)
dot=lambda a,b:a@g6@b
perm_sign=lambda p:(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
eps6=np.zeros((6,)*6)
for p in it.permutations(range(6)): eps6[p]=perm_sign(p)     # eps_{012345}=+1
def wedge3(a,b,c):                                           # lower-index covectors
    T=np.einsum('i,j,k->ijk',a,b,c); out=0
    for p in it.permutations(range(3)): out=out+perm_sign(p)*np.transpose(T,p)
    return out
up=lambda H:np.einsum('ijk,ia,jb,kc->abc',H,g6,g6,g6)
star=lambda H:np.einsum('mnpabc,abc->mnp',eps6,up(H))/6      # output indices first
def stress(A,B):                                             # A_mab B_n^ab + (A<->B)
    X=np.einsum('mab,nab->mn',A,np.einsum('ncd,ca,db->nab',B,g6,g6)); return X+X.T
low=lambda v:g6@v
# The manuscript calls these 'covectors'.  Read literally (components dx^a) both H_i are
# ANTI-self-dual for eps_012345=+1, output indices first.  They are self-dual only when
# e_a are vectors whose index is then lowered with the mostly-plus metric.
p1,p2=E[0]+E[1],E[0]-E[1]; u=E[2]+1j*E[3]; v=E[2]-1j*E[3]
def fixture(f): return (wedge3(f(p1),f(u),f(E[4]-1j*E[5]))/2**.5, wedge3(f(p2),f(u),f(E[4]+1j*E[5]))/2**.5)
for H in fixture(lambda a:a): close(star(H),-H,'literal covector reading is anti-self-dual')
H1,H2=fixture(low)
for H in (H1,H2): close(star(H),H,'self-duality')
K=stress(H1,H2); close(K,-8*np.outer(u,u),'K'); close(v@g6@K@g6@v,-32,'eps:K')
kg=-p1-p2+0j; kg2=dot(kg,kg)+4; close(kg2,0,'11D null graviton')
print('PASS fixture: self-dual, K=-8uu, eps:K=-32, null graviton')

def kin(m,th,ph,E0=1.0):
    q=np.sqrt(E0**2-m**2); n=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])
    return np.r_[E0,q*n],np.r_[E0,-q*n]
g4=np.diag([-1.,1,1,1]); d4=lambda a,b:a@g4@b
s0=np.eye(2); sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1])
# mostly-minus Dirac matrices; u_a contraction is sign-insensitive in |amp|^2
G=[np.block([[s0*0,s0],[s0,s0*0]])]+[np.block([[0*s0,s],[-s,0*s0]]) for s in (sx,sy,sz)]
u4=np.r_[0,0,1,1j]
slash=lambda a:a[0]*G[0]-a[1]*G[1]-a[2]*G[2]-a[3]*G[3]
def sectors4(m,th,ph):
    l,lp=kin(m,th,ph); lu=d4(l,u4); lpu=d4(lp,u4)
    scal=abs(2*lu*lpu)**2
    M=slash(u4); Mb=slash(u4.conj())
    # T_uu=(i/2) psibar gamma_u <d_u> psi -> ubar(l) gamma_u v(l') (l-l')_u/2
    dirac=abs((lu-lpu)/2)**2*np.trace((slash(l)+m*np.eye(4))@M@(slash(lp)-m*np.eye(4))@Mb).real
    def pols(k):
        out=[]
        e0=k; A=np.linalg.svd((g4@k)[None,:])[2][1:]        # k.e=0 subspace
        Gm=A@g4@A.T; w,V=np.linalg.eigh(Gm); assert min(w)>0
        return (V.T@A)/np.sqrt(w)[:,None]
    proca=0
    for e in pols(l):
        for f in pols(lp):
            F=np.outer(l,e)-np.outer(e,l); Fp=np.outer(lp,f)-np.outer(f,lp)
            Fu=F@g4@u4; Fpu=Fp@g4@u4
            fu=-(u4@g4@F); fpu=-(u4@g4@Fp)
            # both legs outgoing: field strengths i l^e, i l'^f -> product -F F'
            amp=-2*(fu@g4@fpu)+2*m*m*d4(e,u4)*d4(f,u4)
            proca+=abs(amp)**2
    return scal,dirac,proca,lu*np.conj(lu),l,lp
def ratios4(m,th,ph):
    S,D,P,q2,*_=sectors4(m,th,ph); return 4*D/S,P/S,q2.real
for m,th,ph in [(.05,1.1,.3),(.3,.7,.2),(.6,1.3,2.),(.9,.4,1.1),(.99,1.5,.1)]:
    F,P,q2=ratios4(m,th,ph); r=4/q2                        # W/x=s/q_perp^2, s=4
    close(F,4*(r-2),'fermion sector'); 
    close(P,(r-2)**2-1,'Proca = tensor sector')
    assert F>=0 and P>=0
    close(5+F+P,r*r,'total')
print('PASS explicit Dirac/Proca sums give 4x(W-2x), (W-2x)^2-x^2, all positive')
# angular averages by quadrature, compared with the manuscript table
x,w=np.polynomial.legendre.leggauss(24)
for m in (.05,.4,.8,.95):
    b2=1-m*m; tot=np.zeros(3)
    for c,wt in zip(x,w):
        S,D,P,*_=sectors4(m,np.arccos(c),.37)              # phi-independent
        tot+=wt*np.array([S,4*D,P])
    # u lies in the 2-3 plane (components 2,3 of the 4-vector), average over sphere:
    # polar angle is measured from the third spatial axis, so average phi as well
    tot=np.zeros(3)
    for c,wt in zip(x,w):
        for ph in 2*np.pi*np.arange(12)/12:
            S,D,P,*_=sectors4(m,np.arccos(c),ph); tot+=wt*np.array([S,4*D,P])
    close(tot[1]/tot[0],20/b2-8,'fermion average'); close(tot[2]/tot[0],30/b2**2-20/b2+3,'tensor average')
    close(5+(tot[1]+tot[2])/tot[0],30/b2**2,'total average')
print('PASS table: 20/b^2-8, 30/b^4-20/b^2+3, 30/b^4')

# --- six-dimensional tensors at generic KK momentum -------------------------
def null6(l4,k): return np.r_[l4,k]
def sd_pols(k):
    """Orthonormal basis of the 3 self-dual polarisations H=k^e^f, real momentum k."""
    Q=np.linalg.svd((g6@k)[None,:])[2][1:]
    Gm=Q@g6@Q.T; w,V=np.linalg.eigh(Gm); keep=w>1e-9; T=(V.T@Q)[keep]/np.sqrt(w[keep])[:,None]
    assert len(T)==4
    kl=low(k); L=[low(t) for t in T]; B=[wedge3(kl,L[a],L[b]) for a,b in it.combinations(range(4),2)]
    Pm=[(X+star(X))/2 for X in B]
    # inner product through the energy density coefficient (positive)
    gram=np.array([[(X[0]*Y[0].conj()).sum().real for X in Pm] for Y in Pm])
    w,V=np.linalg.eigh(gram); keep=w>1e-9*max(w); assert keep.sum()==3
    return [sum(V[i,j]*Pm[i] for i in range(6))/np.sqrt(w[j]) for j in range(6) if keep[j]],k[0]
def rand_cut():
    m=rng.uniform(.1,.9);a,b=rng.uniform(0,np.pi),rng.uniform(0,2*np.pi);l,lp=kin(m,a,b);c=rng.uniform(0,2*np.pi)
    kk=m*np.array([np.cos(c),np.sin(c)]); return np.r_[l,kk],np.r_[lp,-kk]
ul,vl=low(u),low(v)   # u has only 2,3 components so low(u)=u
for _ in range(4):
    l,lp=rand_cut(); close(dot(l,l),0,'null'); close(2*dot(l,lp),-4,'2 l.lp=-s')
    A,_=sd_pols(l); B,_=sd_pols(lp)
    # canonical: T_mn=c H_mab H_n^ab with <k|T_00|k>=2 k0^2 ; gram normalised H_0ab H_0ab*=1
    # one-particle expectation 2c*1 = 2 k0^2 -> rescale polarisations by k0, c=1
    amp=np.array([[u@g6@stress(l[0]*a,lp[0]*b)@g6@u for b in B] for a in A])
    lu=dot(l,u); S=abs(2*lu*dot(lp,u))**2/1.0
    r=4/(abs(lu)**2)
    close((abs(amp)**2).sum()/S,(r-2)**2-1,'6D tensor sector')
    # M5 quartic H1 H2 -> tensor tensor from L4=(1/12) T.T : multilinear part (1/6)(12.34+13.24+14.23)
    for a in A:
        for b in B:
            con=lambda X,Y:np.einsum('mn,mn->',X,g6@Y@g6)
            ch=[con(stress(H1,H2),stress(a,b)),con(stress(H1,a),stress(H2,b)),con(stress(H1,b),stress(H2,a))]
            close(ch[1],ch[0],'channel identity 13.24=12.34'); close(ch[2],ch[0],'channel identity 14.23=12.34')
            # equals the scalar-type coupling (1/2) T12.T34
            close(sum(ch)/6,ch[0]/2,'tensor quartic = universal stress coupling')
            close(ch[0],-8*u@g6@stress(a,b)@g6@u,'and it is the T_uu insertion')
print('PASS 6D chiral tensors: three stress channels equal, H1H2 vertex = T_uu insertion, sector weight')
# DBI fixes 1/12: for H->F reduction T6.T6/12 = T4.T4/8
def embed(F,Fs):
    H=np.zeros((6,6,6),complex)
    for (X,i) in ((Fs,4),(F,5)):
        for m in range(4):
            for n in range(4):
                for (p,sg) in (((m,n,i),1),((n,i,m),1),((i,m,n),1)): H[p]+=X[m,n]
    return H
F=rng.normal(size=(4,4));F=F-F.T
eps4=np.zeros((4,)*4)
for p in it.permutations(range(4)): eps4[p]=perm_sign(p)
Fs=np.einsum('mnab,ac,bd,cd->mn',eps4,g4,g4,F)/2
for sg in (1,-1):
    H=embed(F,sg*Fs)
    if np.max(abs(star(H)-H))<1e-9: break
else: raise AssertionError('no self-dual lift')
T6=stress(H,H)/2/4            # K6/4 convention, diagonal: H_mab H_n^ab/4
T4=F@g4@F.T; T4=T4-g4*np.trace(g4@T4)/4
close(T6[:4,:4],T4,'H lift gives Maxwell stress (K6=4K4)')
close(np.einsum('mn,mn->',T6,g6@T6@g6)/12,np.einsum('mn,mn->',T4,g4@T4@g4)/8,'T6^2/12=T4^2/8')
print('PASS K6=4K4 lift and DBI fixes the tensor quartic coefficient')
