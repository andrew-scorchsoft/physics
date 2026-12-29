import numpy as np
# V(h)=1/4(dk hij)^2-1/2(di hij)^2+1/2 di hij dj h-1/4(dh)^2 ; H = E_ij^2 - kappa E^2 + V + U R^2
S=[];rng=np.random.default_rng(1)
for i in range(3):
  for j in range(i,3):
    m=np.zeros((3,3));m[i,j]=m[j,i]=1;S.append(m/np.linalg.norm(m))
S=np.array(S)
def form(f): # symmetric matrix of a quadratic form
  n=len(S);M=np.zeros((n,n))
  for a in range(n):
    for b in range(n): M[a,b]=(f(S[a]+S[b])-f(S[a])-f(S[b]))/2
  return M
def V(k): 
  k2=k@k
  return lambda h:k2*np.sum(h*h)/4-(h@k)@(h@k)/2+(k@h@k)*np.trace(h)/2-k2*np.trace(h)**2/4
R=lambda k:(lambda h:(k@k)*np.trace(h)-k@h@k)
k=rng.normal(size=3);xi=rng.normal(size=3);g=np.outer(k,xi)+np.outer(xi,k)
A=form(V(k));print('gauge invariance',abs(A@np.einsum('aij,ij->a',S,g)).max())
def freq2(kvec,kap,U):
  # restrict to Gauss-law surface k_i E_ij=0 ; w^2 = eig( K_red V_red )
  C=np.array([[ (s@kvec)[i] for s in S] for i in range(3)]);_,_,vt=np.linalg.svd(C);B=vt[3:]
  Kn=form(lambda e:np.sum(e*e)-kap*np.trace(e)**2);Vv=form(V(kvec))+U*form(lambda h:R(kvec)(h)**2)
  return np.sort(np.linalg.eigvals((2*B@Kn@B.T)@(2*B@Vv@B.T)).real)
for kap in(0,.3,.49,.5,.6):
  for q in(1,.1,.01): print('kappa',kap,'k',q,'w2/k2 with U=1:',np.round(freq2(q*k/np.linalg.norm(k),kap,1.)/q**2,3))
