"""Independent superspace checks for manuscript section 3.

A. Uniqueness: the eight projected supercharges acting on the 2^8-dimensional
   two-particle Grassmann space have a one-dimensional common kernel, equal to
   prod(eta_l + i eta_l').
B. H1,H2 of section 2 are rank-one self-dual bispinors aa and bb, and a^b is
   proportional to u.  This is the clean form of the external selection.
C. HSW tensor kernel <a b c d>^2 against the component L4=T.T/12 vertex, and the
   scalar kernel (u.l')^2, with ONE common constant over random massive cuts.
"""
import itertools as it, numpy as np
rng=np.random.default_rng(3)
def need(ok,msg):
    if not ok: raise AssertionError(msg)
# ---- A
n=8; Z=np.diag([1.,-1]);P=np.array([[0,0],[1.,0]]);I2=np.eye(2)
def jw(i):
    M=np.eye(1)
    for j in range(n): M=np.kron(M,Z if j<i else P if j==i else I2)
    return M
eta=[jw(i) for i in range(n)]; det_=[m.T for m in eta]     # eta_i , d/d eta_i
ix=lambda leg,I,a:4*leg+2*I+a                                # leg 0=l,1=l'
c=1.7; lam={0:np.sqrt(c)*np.eye(2),1:1j*np.sqrt(c)*np.eye(2)}
ops=[]
for A in range(2):
    for I in range(2):
        ops.append(sum(lam[L][A,0]*eta[ix(L,I,1)]-lam[L][A,1]*eta[ix(L,I,0)] for L in (0,1)))
        ops.append(sum(lam[L][A,a]*det_[ix(L,I,a)] for L in (0,1) for a in (0,1)))
s=np.linalg.svd(np.vstack(ops))[1]; need((s<1e-10).sum()==1,'kernel not one-dimensional')
vac=np.zeros(2**n);vac[0]=1; F=vac.astype(complex)
for I in (0,1):
    for a in (0,1): F=(eta[ix(0,I,a)]+1j*eta[ix(1,I,a)])@F
need(max(np.linalg.norm(o@F) for o in ops)<1e-10 and np.linalg.norm(F)>.1,'kernel vector')
print('PASS projected Ward kernel: 8 charges, dimension exactly 1, prod(eta+i eta\')')
# ---- B,C
g=np.diag([-1.,1,1,1,1,1])
s0=np.eye(2);sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1.])
G4=[np.kron(sx,s0)*1j]+[np.kron(sy,s) for s in (sx,sy,sz)]; G5=np.kron(sz,s0)  # Euclid signs: G0^2=-1
E4=[np.kron(sx,s0)]+G4[1:]+[G5]                         # five anticommuting hermitian squares +1
Gam=[np.kron(sx,M) for M in E4]+[np.kron(sy,np.eye(4))] # six, all squares +1
Gam=[1j*Gam[0]]+Gam[1:]                                 # mostly plus
for m in range(6):
    for k in range(6): need(np.allclose(Gam[m]@Gam[k]+Gam[k]@Gam[m],2*g[m,k]*np.eye(8)),'Clifford')
chi=Gam[0]
for M in Gam[1:]: chi=chi@M
w,V=np.linalg.eigh(chi/ (1 if np.allclose(chi@chi,np.eye(8)) else 1j)); need(np.allclose(abs(w),1),'chirality')
Vp=V[:,w>0];Vm=V[:,w<0]
# charge conjugation C with C Gam C^-1 = -Gam^T : solve linear system, pick same-chirality-antisymmetric momenta
rows=np.vstack([np.kron(np.eye(8),M.T)+np.kron(M.T,np.eye(8)) for M in Gam]) # Gam^T C + C Gam=0, row-major vec
C=np.linalg.svd(rows)[2][-1].conj().reshape(8,8); need(max(np.linalg.norm(M.T@C+C@M) for M in Gam)<1e-9,'C')
Cinv=np.linalg.inv(C)
def bisp(M):                                             # M C^-1 restricted to a single chirality pair
    X=M@Cinv; out=[]
    for U in (Vp,Vm): out.append(U.conj().T@X@U.conj())
    return out
slash=lambda v:sum(g[m,m]*v[m]*Gam[m] for m in range(6))
e=np.eye(6);p1,p2=e[0]+e[1],e[0]-e[1];u=e[2]+1j*e[3];v=e[2]-1j*e[3]
def H3(a,b,c):                                           # a^b^c slashed (antisymmetrised gamma)
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*slash([a,b,c][p[0]])@slash([a,b,c][p[1]])@slash([a,b,c][p[2]]) for p in it.permutations(range(3)))/6
B1=bisp(H3(p1,u,e[4]-1j*e[5])); B2=bisp(H3(p2,u,e[4]+1j*e[5])); U=bisp(slash(u)); W_=bisp(slash(v))
ch=int(np.linalg.norm(B1[1])>np.linalg.norm(B1[0]))
need(np.linalg.norm(B1[1-ch])<1e-9 and np.linalg.norm(B2[1-ch])<1e-9,'not a single chirality')
S1,S2,Uab=B1[ch],B2[ch],U[ch]
for S in (S1,S2):
    sv=np.linalg.svd(S)[1]; need(np.allclose(S,S.T) and sv[1]<1e-9*sv[0],'bispinor not symmetric rank one')
def root(S):
    U_,s_,_=np.linalg.svd(S); a=U_[:,0]; return a*np.sqrt(a.conj()@S@a.conj())
a,b=root(S1),root(S2); need(np.allclose(np.outer(a,a),S1),'aa')
ab=np.outer(a,b)-np.outer(b,a); i=np.unravel_index(np.argmax(abs(Uab)),Uab.shape); k=ab[i]/Uab[i]
need(np.allclose(ab,k*Uab),'a^b not proportional to u'); print('PASS H1=aa, H2=bb rank one and a^b ~ u')
eps=np.zeros((4,)*4)
for p in it.permutations(range(4)): eps[p]=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
br=lambda *x:np.einsum('ABCD,A,B,C,D->',eps,*x)
def w3(x,y,z):
    T=np.einsum('i,j,k->ijk',x,y,z)
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*np.transpose(T,p) for p in it.permutations(range(3)))
def stress(A,B):
    X=np.einsum('mab,nab->mn',A,np.einsum('ncd,ca,db->nab',B,g,g)); return X+X.T
def hw(l):
    """random highest-weight self-dual polarisation l^n1^n2 (n1,n2 null, orthogonal, _|_ l)"""
    Q=np.linalg.svd((g@l)[None,:])[2][1:]; w,V=np.linalg.eigh(Q@g@Q.T); T=(V.T@Q)[w>1e-9]/np.sqrt(w[w>1e-9])[:,None]
    R=np.linalg.qr(rng.normal(size=(4,4)))[0]@T
    for s in (1,-1):
        n1,n2=R[0]+1j*R[1],R[2]+s*1j*R[3]; M=bisp(H3(l,n1,n2))
        if np.linalg.norm(M[1-ch])<1e-9: return w3(g@l,g@n1,g@n2),root(M[ch])
    raise AssertionError('no self-dual lift')
dot=lambda x,y:x@g@y
H1,H2=[w3(g@x,g@u,g@z) for x,z in ((p1,e[4]-1j*e[5]),(p2,e[4]+1j*e[5]))]
con=lambda X,Y:np.einsum('mn,mn->',X,g@Y@g); ct=[];cs=[]
for _ in range(6):
    m=rng.uniform(.1,.9);q=np.sqrt(1-m*m);nn=rng.normal(size=3);nn/=np.linalg.norm(nn);t=rng.uniform(0,6.28)
    kk=m*np.array([np.cos(t),np.sin(t)]);l=np.r_[1,q*nn,kk];lp=np.r_[1,-q*nn,-kk]
    A,c_=hw(l);B,d_=hw(lp)
    quart=(con(stress(H1,H2),stress(A,B))+con(stress(H1,A),stress(H2,B))+con(stress(H1,B),stress(H2,A)))/6
    ct.append(quart/br(a,b,c_,d_)**2)
    L=bisp(slash(lp))[ch]; i=np.unravel_index(np.argmax(abs(L)),L.shape)  # l'^{AB}=lam+^lam-
    U_,s_,Vh=np.linalg.svd(L); need(s_[2]<1e-9,'momentum bispinor rank two')
    pf=np.einsum('ABCD,A,B,CD->',eps,a,b,L)/2
    cs.append(dot(u,l)*dot(u,lp)/pf**2)
ct,cs=np.array(ct),np.array(cs)
need(np.allclose(ct,ct[0]) and np.allclose(cs,cs[0]),'kernel not proportional')
print('PASS component tensor vertex = const*<a b c d>^2, scalar = const*<a b l\' l\'>^2 on random massive cuts')
