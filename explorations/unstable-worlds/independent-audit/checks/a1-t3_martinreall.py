"""Independent check at the Kaehler-Einstein point (2,2): eigenvalues of Hodge Laplacian on primitive co-closed (1,1)-forms in the 8,
then Martin-Reall mass formula; plus scalar harmonics etc."""
from modes import *
np.set_printoptions(linewidth=170,precision=8,suppress=True)
b=BG(2,2); I=slice(5,None); n=8
def pad(t,p):
    z=np.zeros((11,)*p+(n,)); z[(I,)*p]=t; return z
D=lambda t,p:b.D(pad(t,p),p,0.)[(I,)*(p+1)]
d=lambda t,p:(p+1)*antisym(D(t,p),p+1)
dd=lambda t,p:-np.einsum('mm...->...',D(t,p))      # d^dagger
def mat(op,dom,cod,p,q): return np.array([[ (c*op(t)).sum() for t in dom] for c in cod])
T=[b.inv(0,0),b.inv(1,0),b.inv(2,0),b.inv(3,0)]
c2=2/b.L2; print('c^2',c2)
dm=[mat(lambda t:d(t,p)/np.sqrt(factorial(p+1)/factorial(p)),T[p],T[p+1],p,p+1) for p in range(3)]  # unit-normalised (tensor norm 1 -> form norm)
Lap=[dm[p].T@dm[p]+(dm[p-1]@dm[p-1].T if p else 0) for p in range(3)]
for p in range(3): print('Hodge spectrum of %d-forms in 8, units c^2:'%p,np.linalg.eigvalsh(Lap[p])/c2)
# closedness of d
print('d^2',abs(dm[1]@dm[0]).max(),abs(dm[2]@dm[1]).max())
# J: closed invariant, G=c J^J -> J ~ *G/(2c)
h=np.array([b.fl[i]/b.A[i] for i in range(3)]); J=np.zeros((6,6))
for v,(i,j) in [(h[0],(0,1)),(-h[1],(2,3)),(h[2],(4,5))]: J[i,j]=v;J[j,i]=-v
J/=abs(h[0]); print('J^2=-1',abs(J@J+np.eye(6)).max(),' nabla J',abs(b.D(pad(J[...,None]*np.ones(1),2)[...,:1]*0,2,0)).max())
P11=np.array([[ (c*np.einsum('mp,nq,mna->pqa',J,J,t)).sum() for t in T[2]] for c in T[2]])   # +1 on (1,1)
tr=np.array([[ (c*np.einsum('mn,mna->a',J,t)).sum() for t in T[2]] for c in T[0]])
con=np.concatenate([P11-np.eye(12),tr,dm[1].T])
u,sv,vt=np.linalg.svd(con); V=vt[(sv>1e-9).sum():].T
w=np.linalg.eigvalsh(V.T@Lap[2]@V)/c2; print('primitive transverse (1,1), lambda/c^2:',w, 'invariance',abs(Lap[2]@V-V@(V.T@Lap[2]@V)).max())
print('9-sqrt33, 8, 9+sqrt33:',9-33**.5,9+33**.5)
print('MR m^2L^2:',[ (2*y+4-np.sqrt(64*y+16),2*y+4+np.sqrt(64*y+16)) for y in w])
con=np.concatenate([P11+np.eye(12),dm[1].T]);u,sv,vt=np.linalg.svd(con); V=vt[(sv>1e-9).sum():].T
print('(2,0)+cc transverse:',np.linalg.eigvalsh(V.T@Lap[2]@V)/c2 if V.shape[1] else None)
# Which gauge vectors xi_m have purely hermitian Killing deformation (anti-hermitian part of grad_(m xi_n) = 0)?
# For those, Martin-Reall's gauge choice B=0 fixes nothing and their extra equations (00eq3),(01eq3) are gauge choices.
Yt=T[1]; Ls=Lap[1]; w1,v1=np.linalg.eigh(Ls); nrm=[]
def ahpart(t):
    s=D(t,1); s=s+s.transpose(1,0,2); return .5*(s-np.einsum('mp,nq,pqa->mna',J,J,s))
ops=np.array([ahpart(t).ravel() for t in Yt]).T; u,sv,vt=np.linalg.svd(ops,full_matrices=False)
print('singular values of xi -> antihermitian part of L_xi g:',sv,' kernel dimension',(sv<1e-9).sum())
K=vt[sv<1e-9].T; print('Hodge eigenvalues (c^2) on that kernel:',np.linalg.eigvalsh(K.T@Ls@K)/c2)
