"""Independent C->0, fixed-FI limit of the centred k=2 integral, computed on an explicit slice
of the resolved centred ADHM space.  Uses only SWY (4.11)-(4.12): S_K, S_D.
X2 = I2/(16 pi^2), I2 = int_M dvol * Berezin[ exp(1/4 J G^-1 J) ]  (derivation.md, section B)."""
import numpy as np, itertools, sys
from scipy.integrate import quad
s0=np.eye(2,dtype=complex)
tau=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
T=[s0/np.sqrt(2)]+[t/np.sqrt(2) for t in tau]           # Tr t t = delta
sig=[s0]+[1j*t for t in tau]                            # sigma_mu, a_{alpha alphadot}
EPS=np.array([[0,1],[-1,0]],complex)
def comm(x,y): return x@y-y@x
def etabar(c,m,n,bar=True):
    # indices 0..3 ; sigma_0=1.  sigmabar_{mn}= i etabar^c tau^c computed from matrices
    sb=[s0]+[-1j*t for t in tau]
    M=0.5*(sb[m]@sig[n]-sb[n]@sig[m]) if bar else 0.5*(sig[m]@sb[n]-sig[n]@sb[m])
    return (np.trace(M@tau[c])/2/1j).real
EB=np.array([[[etabar(c,m,n) for n in range(4)] for m in range(4)] for c in range(3)])
def moment(a,w):
    # w: 2(alphadot) x k ;  matrix (W^c)_i^j = wbar^j tau^c w_i , wbar^{ad}=conj(w_ad)
    out=[]
    for c in range(3):
        W=np.einsum('aj,ab,bi->ij',w.conj(),tau[c],w)
        A=sum(1j*EB[c,m,n]*a[m]@a[n]*2 for m in range(4) for n in range(4) if m<n)
        A=sum(1j*EB[c,m,n]*comm(a[m],a[n]) for m in range(4) for n in range(4))
        out.append(W+A)
    return out
# vector coordinates: a^t_mu (t=1..3), Re w, Im w  -> flat metric  Tr da^2+|dw|^2
def pack(a,w): return np.concatenate([[np.trace(a[m]@T[t]).real for m in range(4) for t in (1,2,3)],w.real.ravel(),w.imag.ravel()])
def unpack(v):
    a=[sum(v[3*m+t-1]*T[t] for t in (1,2,3)) for m in range(4)]
    return a,(v[12:16]+1j*v[16:20]).reshape(2,2)
def gauge(a,w,t):  # delta a=i[t,a], delta w_i = i t_i^j w_j
    return pack([1j*comm(T[t],a[m]) for m in range(4)],1j*np.einsum('ij,aj->ai',T[t],w))
def L_matrix(a,w,s=(1j,1j,-1)):
    """rows: (alphadot, adjoint t=0..3); cols: theta_alpha^t (alpha=1,2;t=1..3), mu_i, mubar^i.
    s_1 mubar^j w_{ad,i} + s_2 wbar_ad^j mu_i + s_3 [theta^alpha,a_{alpha ad}],
    theta^alpha=eps^{ab}theta_b; wbar_ad=eps_{ad bd} wbar^bd (eps_{1.2.}=-1)"""
    a_s=[[sum(sig[m][al,ad]*a[m] for m in range(4)) for ad in range(2)] for al in range(2)]
    # moment() uses wbar_ad (tau)^ad_bd w^bd, i.e. array w = w^{ad}, wbar_ad = conj(w^ad);
    # LL^dagger = G x 1 on the level set (checked) selects this reading.
    wb_low=w.conj(); w=np.einsum('ab,bi->ai',-EPS,w)
    L=np.zeros((8,10),complex)
    for ad in range(2):
        for t in range(4):
            r=4*ad+t
            for b in range(2):
                for u in (1,2,3):
                    M=sum(EPS[al,b]*comm(T[u],a_s[al][ad]) for al in range(2))
                    L[r,3*b+u-1]=s[2]*np.trace(M@T[t])
            # matrix M_i^j ; trace with T_j^i
            for i in range(2):
                L[r,6+i]=s[1]*sum(wb_low[ad,j]*T[t][j,i] for j in range(2))
                L[r,8+i]=s[0]*sum(w[ad,j]*T[t][i,j] for j in range(2))
    return L
def kforms(z):
    """K_t: J^a_t = Sigma^a_{AB} psi^A^T K_t psi^B ; exp(-S_K)=exp(chi.J).
    S_K = -z*Sigma theta^alpha[chi,theta_alpha] - 2i Sigma mubar mu chi"""
    K=[]
    for t in range(4):
        M=np.zeros((10,10),complex)
        for al in range(2):
            for b in range(2):
                for u in (1,2,3):
                    for v in (1,2,3):
                        # Tr theta^al [T,theta_al] = eps^{al b} theta_b^u theta_al^v Tr(T_u [T_t,T_v])
                        M[3*b+u-1,3*al+v-1]+=z*EPS[al,b]*np.trace(T[u]@comm(T[t],T[v]))
        for i in range(2):
            for j in range(2):
                M[8+j,6+i]+=2j*T[t][j,i]        # mubar^j mu_i chi_j^i
        K.append((M+M.T)/2)                      # Sigma antisym x Grassmann => symmetric part
    return K
# exterior algebra on 8 generators psi^{A,i}
def ext_top(quart):
    """quart: dict mask->coef (degree 4). returns coefficient of top in exp = quart^2/2"""
    tot=0
    for m1,c1 in quart.items():
        m2=255^m1
        if m2 in quart: tot+=c1*quart[m2]*sgn(m1,m2)
    return tot/2
def sgn(m1,m2):
    s=0
    for i in range(8):
        if m2>>i&1: s+=bin(m1>>(i+1)).count('1')
    return -1 if s&1 else 1
def wedge(seq):
    m=0;s=1
    for g in seq:
        if m>>g&1: return 0,0
        s*=sgn(m,1<<g); m|=1<<g
    return m,s
PERM=[(p,round(np.linalg.det(np.eye(4)[list(p)]))) for p in itertools.permutations(range(4))]
def berezin(kk,Ginv):
    # 1/4 G^-1 J^a J^a , Sigma^a_AB Sigma^a_CD=2 eps_ABCD ; kk[t] 2x2 symmetric ; psi^{A}_i index 2A+i
    R=0.5*np.einsum('tu,tij,ukl->ijkl',Ginv,kk,kk)
    q={}
    for p,sg in PERM:
        for i,j,k,l in itertools.product(range(2),repeat=4):
            m,s=wedge([2*p[0]+i,2*p[1]+j,2*p[2]+k,2*p[3]+l])
            if s: q[m]=q.get(m,0)+sg*s*R[i,j,k,l]
    return ext_top(q)
def slice_pt(x,zeta):
    y=np.sqrt(-2*x*x+np.sqrt(4*x**4+zeta**2))
    N=np.array([[x,y],[0,-x]],complex)
    P=zeta*np.eye(2)-comm(N,N.conj().T)
    ev,U=np.linalg.eigh(P); I=U[:,1]*np.sqrt(ev[1])
    return N,I,ev
def embed(B1,B2,I,conv):
    """search embedding so that moment map = (0,0,zeta) : B=X-iY type"""
    pass
def field(B1,B2,I):
    # B1=(a1 - i a2)/n style;  normalisation fixed by moment()
    h=lambda B:((B+B.conj().T)/2,(B-B.conj().T)/2j)
    return h(B1),h(B2)
if __name__=="__main__":
    pass
