"""Independent build of the SWY (4.11) fermion pencil. No import from the repo."""
import numpy as np
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]).astype(complex)]
I2=np.eye(2,dtype=complex)
t=[x/np.sqrt(2) for x in s]+[I2/np.sqrt(2)]
# 't Hooft symbols as typeset A.7
LC=np.zeros((3,3,3));
for (a,b,c) in [(0,1,2),(1,2,0),(2,0,1)]: LC[a,b,c]=1; LC[a,c,b]=-1
def eta(a,bar):
    m=np.zeros((4,4)); m[:3,:3]=LC[a]; sg=-1 if bar else 1
    m[3,a]=sg; m[a,3]=-sg; return m
Sig=[eta(a,0).astype(complex) for a in range(3)]+[1j*eta(a,1) for a in range(3)]
Sigb=[-eta(a,0).astype(complex) for a in range(3)]+[1j*eta(a,1) for a in range(3)]
sigma=[1j*x for x in s]+[I2]   # mu=1,2,3,4 ordering consistent with A.7 and the notebook G4
epsU=np.array([[0,1],[-1,0]],complex)  # undotted eps^{12}=+1
epsD=-epsU                              # dotted eps^{1.2.}=-1 (upper); lower also -1
# index maps
L=lambda ad,A,c: 16*ad+4*A+c           # 0..31
T=lambda al,A,c: 32+12*al+3*A+c        # 32..55
M_=lambda i,A: 56+4*i+A                # mu_i^A 56..63
Mb=lambda i,A: 64+4*i+A                # mubar^{iA}
f=np.array([[[np.trace(x@(y@z-z@y)) for z in t] for y in t] for x in t]) # Tr t_x[t_y,t_z]
def pencil(a,chi,w,c=None,C=0.5,lower=+1):
    """psi^T B psi /2 = fermion bilinear of S. lower=+-1: wbar_adot = lower*eps_{ab}wbar^b."""
    c=dict(ll=1,tt=1,ta=1,mm=1,b=1,w=1)|(c or {})
    B=np.zeros((72,72),complex)
    def add(i,j,v): B[i,j]+=v; B[j,i]-=v
    ich=np.einsum('ac,xcz->axz',chi,f)   # Tr t_x[chi_a,t_z]
    ia=np.einsum('mc,xzc->mxz',a,f[:,:,:3]) # Tr t_x [t_z, a_mu]  -> index (x,z)
    # 2C*(-1/2) Sigb^{AB} Tr lam_{ad A}[chi, lam^{ad}_B],  lam^{ad}=epsU^{ad bd} lam_bd
    for ad in range(2):
     for bd in range(2):
      if epsD[ad,bd]:
       for A in range(4):
        for D in range(4):
         K=sum(Sigb[q][A,D]*ich[q] for q in range(6))
         for x in range(4):
          for z in range(4):
           v=-C*c['ll']*epsD[ad,bd]*K[x,z]
           if v: B[L(ad,A,x),L(bd,D,z)]+=v; B[L(bd,D,z),L(ad,A,x)]-=v
         K=sum(Sig[q][A,D]*ich[q] for q in range(6))
         for x in range(3):
          for z in range(3):
           # -Sig_{AB} Tr th^{al A}[chi,th_al^B]; th^{al}=eps^{al be}th_be
           v=-c['tt']*epsU[ad,bd]*K[x,z]     # th_{bd}^A , th_{ad}^B  : eps^{ad bd}
           if v: B[T(bd,A,x),T(ad,D,z)]+=v; B[T(ad,D,z),T(bd,A,x)]-=v
    # -2i Sig_{AB} mubar^{jA} chi_{ji} mu_i^B
    chm=np.einsum('ac,cij->aij',chi,np.array(t))
    for A in range(4):
     for D in range(4):
      K=sum(Sig[q][A,D]*chm[q] for q in range(6))
      for j in range(2):
       for i in range(2): add(Mb(j,A),M_(i,D),-2j*c['mm']*K[j,i])
    # i mubar^{jA} w_{ad i} lam^{ad}_{A,ij}... Tr[(mubar w)_i^j (lam)_j^i] = mubar^{jA} w_{ad,i} lam^{ad}_A[j,i]
    wb=w.conj()                           # wbar^{ad}[ad,i]
    wbl=lower*np.einsum('ab,bi->ai',epsD,wb)
    tt=np.array(t)
    for A in range(4):
     for ad in range(2):
      for bd in range(2):
       e=epsD[ad,bd]
       if not e: continue
       for x in range(4):
        for j in range(2):
         add(Mb(j,A),L(bd,A,x), 1j*c['b']*e*sum(w[ad,i]*tt[x][j,i] for i in range(2)))
        for i in range(2):
         # Tr (wbar_ad mu)_i^j lam_j^i = wbar_ad^j mu_i lam_ji
         add(M_(i,A),L(bd,A,x), 1j*c['w']*e*sum(wbl[ad,j]*tt[x][j,i] for j in range(2)))
    # -[th^{al A}, a_{al ad}] lam^{ad}_A : -Tr [th,a] lam = -Tr lam [th,a]
    for al in range(2):
     for be in range(2):
      if not epsU[al,be]: continue
      for ad in range(2):
       for bd in range(2):
        if not epsD[ad,bd]: continue
        for m in range(4):
         sg=sigma[m][al,ad]
         if not sg: continue
         for A in range(4):
          for x in range(4):
           for z in range(3):
            # Tr[th^{al},a]lam^{ad}: theta coefficient first
            v=np.trace((tt[z]@sum(a[m,q]*tt[q] for q in range(3))-sum(a[m,q]*tt[q] for q in range(3))@tt[z])@tt[x])
            if v: add(T(be,A,z),L(bd,A,x),-c['ta']*epsU[al,be]*epsD[ad,bd]*sg*v)
    return B
def split(x): 
    w=x[36:].reshape(2,2,2); return x[:12].reshape(4,3),x[12:36].reshape(6,4),w[0]+1j*w[1]
def coeffs(c=None,**k): 
    return np.array([pencil(*split(e),c=c,**k) for e in np.eye(44)])
def comm(a,b): return a@b-b@a
def etab(cc): return eta(cc,1)
def SB(x,C=0.5):
    a,ch,w=split(x); tt=np.array(t)
    A=np.einsum('mc,cij->mij',a,tt[:3]); X=np.einsum('mc,cij->mij',ch,tt)
    r=0
    for p in X:
        for q in X: r-=2*C*np.trace(comm(p,q)@comm(p,q)).real
        for q in A: r-=np.trace(comm(p,q)@comm(p,q)).real
        r+=np.trace(p@p@np.einsum('ai,aj->ij',w,w.conj())).real
    for cc in range(3):
        W=np.einsum('ai,ab,bj->ij',w,s[cc].T,w.conj()) # wbar^{j a} tau_ab w_{b i}
        Y=W+1j*sum(etab(cc)[m,n]*comm(A[m],A[n]) for m in range(4) for n in range(4))
        r+=np.trace(Y@Y).real/(16*C)
    return r
if __name__=="__main__":
    rng=np.random.default_rng(1); 
    B=coeffs(); print('antisym',abs(B+B.transpose(0,2,1)).max())
    # adjoint: a || chi || t3
    for (sa,name) in [(1,'literal'),(-1,'flip c_ll'),(1j,'c_ll*i')]:
        ch=np.zeros((6,4)); ch[0,2]=1.3; a=np.zeros((4,3)); a[0,2]=0.7
        def D(ka,kc): return np.linalg.det(pencil(ka*a,kc*ch,np.zeros((2,2)),c=dict(ll=sa),C=.5)[np.ix_(*[[i for i in range(56) if i<32 and i%4<2 or i>=32 and (i-32)%3<2]]*2)])
        # det ~ (al*a^2+be*chi^2)^16 : find be/al by zero of p(t)
        print(name,'det(a,0)',D(1,0).round(9),'det(0,chi)',D(0,1).round(6),'det(a,chi)',D(1,1).round(6), 'pred + ',D(1,0)*(1+ (abs(D(0,1)/D(1,0)))**(1/16))**16)
