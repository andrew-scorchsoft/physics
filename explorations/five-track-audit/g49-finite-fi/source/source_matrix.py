"""Exact SWY k=2 N=1 coefficient comparison, with explicit competing conventions.
Use Python -B source_matrix.py [path/to/newmc.py] [path/to/full_vector_certificate.py]
Tested on NumPy + SciPy + SymPy. The sampler itself uses floats; the certificate
and source checks are Gaussian-integer checks. Only sparse small values occur.
"""
import hashlib, sys, runpy, numpy as np, sympy as sp
from pathlib import Path
from itertools import product
from contextlib import redirect_stdout
import io
from sympy.polys.domains import ZZ_I as Z

newmc,cert=map(Path,sys.argv[1:] or [
    Path(__file__).resolve().parents[4] / 'papers/gravity/gravity-49/reviews/audit-v4/newmc.py',
    Path(__file__).resolve().parents[1] / 'ward/full_vector_certificate.py'])
for path,sha in [(newmc,'d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'),
                 (cert,'8b3d6bfcff527c4fd81bc4b74549948578ad71326b68db5652cb0e3042039880')]:
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    print(path.name,sha)

zero=Z(0,0)
one=Z(1,0)
j=Z(0,1)
def zmat(shape):return np.full(shape,zero,object)
def eye(n):
    E=zmat((n,n));np.fill_diagonal(E,one);return E
def toZ(x):return np.vectorize(lambda a: Z(int(a.real),int(a.imag)),otypes=[object])(x)
def toC(x):return np.vectorize(lambda a:complex(int(a.x),int(a.y)),otypes=[complex])(x)
def cc(x):return np.vectorize(lambda a:Z(a.x,-a.y),otypes=[object])(x)
def dag(x):return cc(x.T)
def kron(a,b):return np.kron(a,b)
def comm(a,b):return a@b-b@a
def norm(a):return sum((v*Z(v.x,-v.y) for v in a.ravel()),zero)
def tr(a):return a[0,0]+a[1,1]

P=toZ([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]],[[1,0],[0,1]]])
E=P[1]*j
# SWY A.6-7.
eta=zmat((3,4,4));bar=eta.copy()
for a in range(3):
    eta[a,(a+1)%3,(a+2)%3]=bar[a,(a+1)%3,(a+2)%3]=one
    eta[a,3,a]=one;bar[a,3,a]=-one
eta-=eta.transpose(0,2,1).copy();bar-=bar.transpose(0,2,1).copy()
Sig=np.concatenate([eta,bar*j]);Sb=np.concatenate([-eta,bar*j])
assert np.array_equal(Sb,-cc(Sig))
# Source axes 1,2,3,4. Map 0 to -4, as required for (3.11) combined with A.6.
sig=np.array([p*j for p in P[:3]]+[-P[3]])
for u,v in product(range(4),repeat=2):
    assert np.array_equal(sig[u]@dag(sig[v])-sig[v]@dag(sig[u]),
        sum((P[c]*(2*j*eta[c,u,v]) for c in range(3)),zmat((2,2))))
    assert np.array_equal(dag(sig[u])@sig[v]-dag(sig[v])@sig[u],
        sum((P[c]*(2*j*bar[c,u,v]) for c in range(3)),zmat((2,2))))
# d[t,u,v] = sqrt(2) Tr(T_u [T_t,T_v]), T=P/sqrt(2)
d=zmat((4,4,4))
for t,u,v in product(range(4),repeat=3):
    val=tr(P[u]@comm(P[t],P[v]))
    d[t,u,v]=val//Z(2,0)
    assert 2*d[t,u,v]==val
# Source rows are upper theta, upper lambda, mu row, mubar column.
# Return sqrt(2)*M where S_F=psi^T M psi / 2. The action uses + signs,
# and Pf(-M)=Pf(M) at this size. A spin block multiplies the colour trace.
def source(spin):
    out=zmat((44,72,72))
    for u,t in product(range(4),range(3)):
        out[3*u+t,:24,24:56]=kron(spin[u][:8,8:],d[t,:3,:])
    for a,t in product(range(6),range(4)):
        m=out[12+4*a+t]
        m[:24,:24]=kron(spin[4+a][:8,:8],d[t,:3,:3])
        m[24:56,24:56]=kron(spin[4+a][8:,8:],d[t])
        # -2i Sig_AB mubar_i^A mu_j^B chi_ji. Antisymmetry cancels odd swap.
        m[56:64,64:]=kron(Sig[a]*(-2*j),P[t])
    for r in range(8):
        w=zmat((2,2));w.flat[r%4]=j if r>=4 else one
        wb=-E@cc(w)
        m=out[36+r]
        for s,A,t in product(range(2),range(4),range(4)):
            i=24+16*s+4*A+t
            # Move lambda to front. w has colour rows per C.7.
            m[i,56+2*A:58+2*A]= (P[t]@wb[s])*(-j)
            m[i,64+2*A:66+2*A]= (w[s]@P[t])*(-j)
    return out-out.transpose(0,2,1)

def print411(kappa):
    spin=zmat((10,16,16))
    for u in range(4):
        spin[u,:8,8:]=kron(sig[u]*(-kappa),eye(4))
        spin[u,8:,:8]=spin[u,:8,8:].T
    for a in range(6):
        # theta_lower = -E theta_upper, lambda_lower = -E lambda_upper.
        spin[4+a,:8,:8]=kron(E,Sig[a])
        spin[4+a,8:,8:]=kron(-E,Sb[a])
    return spin
def ikkt(s):
    # Explicit Dirac construction A.2,A.4,A.5,A.10,A.12,A.13.
    g4=[np.block([[zmat((2,2)),su],[dag(su),zmat((2,2))]]) for su in sig]
    ch=g4[0]@g4[1]@g4[2]@g4[3]
    assert np.array_equal(ch,np.diag(toZ([1,1,-1,-1]))+zmat((4,4)))
    g6=[np.block([[zmat((4,4)),S],[B,zmat((4,4))]]) for S,B in zip(Sig,Sb)]
    C4=np.block([[-E,zmat((2,2))],[zmat((2,2)),E]])
    C6=kron(P[0]*(-j),eye(4))
    C=kron(C4,C6)
    gamma=[kron(g,eye(8)) for g in g4]+[kron(ch*s,g) for g in g6]
    # Embed theta_lower with upper A, lambda_upper with lower A.
    emb=zmat((32,16));emb[[4,5,6,7,12,13,14,15],:8]=kron(-E,eye(4))
    emb[[16,17,18,19,24,25,26,27],8:]=eye(8)
    spin=np.array([-emb.T@C@g@emb for g in gamma])
    assert np.array_equal(spin,spin.transpose(0,2,1))
    # Also use A.11 with BOTH indices down: Gamma C^{-1} on the
    # dual of the positive subspace (theta_upper^A,lambda_lower_A).
    dual=zmat((32,16));dual[[0,1,2,3,8,9,10,11],:8]=eye(8)
    dual[[20,21,22,23,28,29,30,31],8:]=kron(-E,eye(4))
    assert np.array_equal(C@C,eye(32))
    assert np.array_equal(spin,np.array([-dual.T@g@C@dual for g in gamma]))
    for u in range(4):
        assert np.array_equal(spin[u,:8,8:],kron(sig[u]*j,eye(4)))
    for a in range(6):
        assert np.array_equal(spin[4+a,:8,:8],kron(E*(-j*s),Sig[a]))
        assert np.array_equal(spin[4+a,8:,8:],kron(E*(j*s),cc(Sig[a])))
    if s==one:
        for i,k in product(range(10),repeat=2):
            assert np.array_equal(spin[i]@dag(spin[k])+spin[k]@dag(spin[i]),eye(16)*(2*int(i==k)))
    return spin

# U : source real fields -> implementation. FI h -> Rh, R=(-,+,-).
U=zmat((44,44));U[:12,:12]=kron(np.diag(toZ([1,1,1,-1]))+zmat((4,4)),eye(3))
O=zmat((6,6))
for i,k in enumerate([-2,3,-1,4,6,-5]):O[i,abs(k)-1]=one if k>0 else -one
U[12:36,12:36]=kron(O,eye(4))
U[36:40,36:40]=kron(E,eye(2));U[40:,40:]=kron(-E,eye(2))
assert np.array_equal(U.T@U,eye(44))
assert abs(sp.Matrix(toC(U).real.astype(int)).det())==1
R=[-one,one,-one]
with redirect_stdout(io.StringIO()):
    D=runpy.run_path(str(cert))
N=runpy.run_path(str(newmc))
for i in range(6):
    assert np.array_equal(sum((Sig[k]*O[i,k] for k in range(6)),zmat((4,4))),D['Ss'][i])
B=zmat((44,72,72))
for m,terms in enumerate(D['Ms']):
    for a,b,c in terms:B[m,a,b]=c
delta=np.max(np.abs(np.stack([N['linear'](x) for x in np.eye(44)])*np.sqrt(2)-toC(B)))
print('newmc vs exact B max abs error after sqrt(2) scaling',delta)
assert delta<1e-13
target=zmat(B.shape)
for r,c in zip(*np.nonzero(U)):target[c]=B[r]*U[r,c]

# Given phase exponents e, old fermion = exp(i*pi*e/4)*new fermion.
# At odd e apply pair phases directly, no square root or rounding.
def compare(label,spin,e,ll,q):
    raw=source(spin)
    assert sum(n*p for n,p in zip([24,32,16],e))%8==0
    a=np.repeat(e,[24,32,16])
    assert len(set(a%2))==1
    phase=np.array([one,j,-one,-j],dtype=object)[((a[:,None]+a[None,:])//2)%4]
    m=raw*phase
    goal=target.copy()
    goal[:,24:56,24:56]*=ll;goal[:,56:,56:]*=q
    assert np.array_equal(m,goal)
    print(label,'ll',ll,'q',q,'det +1; coefficients checked',m.size,'nonzeros',np.count_nonzero(m),
          'differences from B',np.count_nonzero(m-target))
    return raw,m
lit,m1=compare('4.11 kappa=1',print411(one),[2,-2,0],-one,j)
alt,m2=compare('4.11 kappa=i',print411(j),[2,4,2],one,-j)
_,m3=compare('4.9 C Gamma printed A.1',ikkt(-j),[0,2,4],-one,j)
_,m4=compare('4.9 C Gamma Euclidean left +',ikkt(one),[3,-1,-1],one,one)
_,m5=compare('4.9 C Gamma Euclidean left -',ikkt(-one),[1,1,-3],one,-one)

def exact_matrix(x,m):
    vals=sum((m[i]*z for i,z in enumerate(x) if z),zmat((72,72)))
    return sp.Matrix([[int(v.x)+sp.I*int(v.y) for v in row] for row in vals])
x=zmat((44,));x[11]=2*one;x[14]=x[15]=one
for lab,m,want in [('literal',m1,24),('B at mapped point',target,40)]:
    mat=exact_matrix(x,m)
    ranks=mat[:56,:56].rank(),mat[56:,56:].rank(),mat.rank()
    assert ranks[2]==want
    print(lab,'adjoint/fundamental/full ranks',ranks)
# Exact demonstration for nonzero Pfaffians, using the natural map.
# A Gaussian-integer identity survives reduction to F_101 with i -> 10.
def modpf(x,m):
    n=101
    mat=sum((m[i]*int(z) for i,z in enumerate(x) if z),zmat((72,72)))
    M=np.array([[(int(v.x)+10*int(v.y))%n for v in row] for row in mat],dtype='int64')
    out=1
    for a in range(0,72,2):
        candidates=np.flatnonzero(M[a,a+1:])
        if not len(candidates):return 0
        b=a+1+candidates[0]
        if b!=a+1:
            M[[a+1,b]]=M[[b,a+1]]
            M[:,[a+1,b]]=M[:,[b,a+1]]
            out=-out
        t=int(M[a,a+1])
        out=out*t%n
        u,v=M[a:a+2,a+2:]
        M[a+2:,a+2:]=(M[a+2:,a+2:]-pow(t,-1,n)*(np.outer(u,v)-np.outer(v,u)))%n
    return out
pfs=[]
for n in [1,2]:
    x=[((i+1)**3+n*i+3)%11-5 for i in range(44)]
    pfs.append([modpf(x,m) for m in [target,m1,m2]])
    print('n',n,'Pf mod 101 [B, printed kappa=1, printed kappa=i]',pfs[-1])
for k in [1,2]:
    assert (pfs[0][0]*pfs[1][k]-pfs[1][0]*pfs[0][k])%101

# Verify moment map and trace source by quadratic polarisation.
# A carries a factor sqrt(2), w does not, so the moment below is doubled.
def bos(x):
    a=x[:12].reshape((4,3))
    A=[sum((p*v for v,p in zip(row,P[:3])),zmat((2,2))) for row in a]
    w=x[36:40].reshape((2,2))+x[40:].reshape((2,2))*j
    y=U@x;V=E@cc(w)
    assert np.array_equal(V,y[36:40].reshape((2,2))+y[40:].reshape((2,2))*j)
    Zm=[sum((aa*su[0,s] for aa,su in zip(A,sig)),zmat((2,2))) for s in range(2)]
    # chi w: H V.T = H w^dag E.T in each transverse axis.
    assert np.array_equal(V.T,dag(w)@E.T)
    assert np.array_equal(E.T@E,eye(2))
    moments=[]
    for c in range(3):
        W=dag(w)@P[c].T@w
        L=2*W+sum((comm(A[u],A[v])*(j*bar[c,u,v]) for u,v in product(range(4),repeat=2) if bar[c,u,v]),zmat((2,2)))
        Wm=V.T@P[c].T@cc(V)
        Lm=2*Wm-sum((comm(dag(Zm[u]),Zm[v])*P[c,u,v] for u,v in product(range(2),repeat=2) if P[c,u,v]),zmat((2,2)))
        assert np.array_equal(Wm,W*R[c])
        assert np.array_equal(Lm,L*R[c])
        assert tr(L)==2*tr(W)
        moments.extend([tr(p@Lm) for p in P])
    return moments
count=0
for i in range(44):
    for k in range(i+1):
        x=eye(44)[i].copy()
        if k!=i:x[k]+=one
        mom=bos(x)
        # B has retained both real and imaginary components for each trace.
        y=U@x
        def poly(f):return sum(int(v)*int(y[a].x)*int(y[b].x) for (a,b),v in f.items())
        for a,val in enumerate(mom):
            assert not val.y
            assert int(val.x)==poly({ab:c for ab,c in D['qpol'][2*a].items() if len(ab)==2})
        count+=1
print('all',count,'quadratic basis/pair checks for W, P+W and projected B moments passed')
print('all source tests passed')
