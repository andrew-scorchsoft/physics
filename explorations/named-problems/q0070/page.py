# Independent check: all trace-free eigenvalues of L=Delta_L-2Lam on Page metric, by left SU(2) spin j. FEM (P3) in chi.
import numpy as np, scipy.linalg as sl, scipy.sparse as sp, scipy.sparse.linalg as sla, sys
nu=[r.real for r in np.roots([1,4,-6,12,-3]) if abs(r.imag)<1e-12 and 0<r.real<1][0]
K=(3+3*nu**2)/(3+nu**2)
import sympy as S
c=S.symbols('c'); n=S.Symbol('n')
x=S.cos(c); U=1-2*n**2*(1-x**2)/((3+n**2)*(1-n**2*x**2)); KK=(3+3*n**2)/(3+n**2)
N=S.sqrt(KK/U); a1=S.sqrt(KK*U)*S.sin(c); b=S.sqrt(KK*(1/n-n*x**2))
H1=S.diff(a1,c)/N/a1; H2=S.diff(b,c)/N/b
fn=S.lambdify((c,n),[N,a1,b,H1,H2,S.diff(H1,c)/N,S.diff(H2,c)/N],'numpy')
eps=np.zeros((4,4,4))
for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]: eps[i,j,k]=1; eps[j,i,k]=-1
def geom(ch):
    N_,a,bb,h1,h2,dh1,dh2=[float(v) for v in fn(ch,nu)]
    A=[1,a,bb,bb]; H=[0,h1,h2,h2]; dH=[0,dh1,dh2,dh2]
    C=np.zeros((4,4,4)); dC=np.zeros((4,4,4))   # [Ea,Eb]=C[a,b,c]Ec ; dC = E0 derivative
    for i in range(1,4):
        C[0,i,i]=-H[i]; C[i,0,i]=H[i]; dC[0,i,i]=-dH[i]; dC[i,0,i]=dH[i]
        for j in range(1,4):
            for k in range(1,4):
                if eps[i,j,k]:
                    v=-2*eps[i,j,k]*A[k]/(A[i]*A[j]); C[i,j,k]=v; dC[i,j,k]=v*(H[k]-H[i]-H[j])
    kos=lambda C:.5*(C.transpose(0,1,2)-np.einsum('abc->cab',C)+np.einsum('bca->cab',C))
    G=kos(C); dG=kos(dC)     # G[c,a,b]=<nabla_c E_a,E_b>
    # R(c,d)E_a = nab_c nab_d E_a - nab_d nab_c E_a - nab_[c,d] E_a
    D=np.zeros((4,4,4,4)); D[0]=dG
    R=D-D.transpose(1,0,2,3)+np.einsum('dae,ceb->cdab',G,G)-np.einsum('cae,deb->cdab',G,G)-np.einsum('cde,eab->cdab',C,G)
    return N_,a,bb,G,R
# trace-free basis
B=[]
for i in range(4):
    for j in range(i+1,4):
        m=np.zeros((4,4)); m[i,j]=m[j,i]=1/np.sqrt(2); B.append(m)
for d in ([1,1,-1,-1],[1,-1,0,0],[0,0,1,-1]):
    m=np.diag(np.array(d,float)); B.append(m/np.linalg.norm(m))
B=np.array(B)
def Js(j):
    m=np.arange(j,-j-1,-1); d=len(m); Jp=np.zeros((d,d))
    for a in range(d-1): Jp[a,a+1]=np.sqrt(j*(j+1)-m[a+1]*(m[a+1]+1))
    return [np.diag(m).astype(complex),(Jp+Jp.T)/2+0j,(Jp-Jp.T)/2j]  # J1 diag, J2, J3 cyclic
def Amat(ch,j):
    N_,a,bb,G,R=geom(ch); J=Js(j); d=len(J[0]); AA=[a,bb,bb]
    T=[]
    for i in range(1,4):
        g=G[i]; act=-(np.einsum('ae,neb->nab',g,B)+np.einsum('be,nae->nab',g,B))
        rho=np.einsum('mab,nab->mn',B,act)
        T.append(np.kron(rho,np.eye(d))+np.kron(np.eye(9),2j*J[i-1]/AA[i-1]))
    ric=np.einsum('cdac->da',R)   # sign fixed below
    s=np.sign(np.trace(ric)); ric=ric*s
    # Rring h_ab=R_{acbd}h^{cd}, with sphere sign: R_{acbd}=g_ab g_cd - g_ad g_cb -> uses R[c,d,a,b]=<R(c,d)a,b>
    # <R(c,d)d,c>=+K on sphere; R_{acbd}:=<R(a,c)d,b>
    Rm=np.einsum('acdb->acbd',R); Rr=np.einsum('mab,acbd,ncd->mn',B,Rm,B)
    chk=np.einsum('acbc->ab',Rm)
    A=sum(t.conj().T@t for t in T)-2*np.kron(Rr,np.eye(d))
    return N_,a,bb,A,chk
if __name__=='__main__':
    for ch in (.3,1.2): print('Ric check',np.abs(Amat(ch,0)[4]-np.eye(4)).max(), 'antiherm rho ok')
    P=3; ne=int(sys.argv[1]); 
    nod=np.linspace(-1,1,P+1); V=np.vander(nod,P+1,increasing=True); Ci=np.linalg.inv(V)
    q,wq=np.polynomial.legendre.leggauss(6)
    phi=np.vander(q,P+1,increasing=True)@Ci
    dphi=np.array([[k*t**(k-1) if k else 0 for k in range(P+1)] for t in q])@Ci
    for j in [0,.5,1,1.5,2,2.5,3]:
        nd=9*int(2*j+1); n_n=ne*P+1; h=np.pi/ne
        rows=[];cols=[];ks=[];ms=[]
        for e in range(ne):
            ke=np.zeros(((P+1)*nd,)*2,complex); me=np.zeros_like(ke)
            for iq in range(6):
                ch=(e+.5+q[iq]/2)*h; N_,a,bb,A,_=Amat(ch,j); W=wq[iq]*h/2*a*bb*bb
                ke+=W/N_*np.kron(np.outer(dphi[iq],dphi[iq])*(2/h)**2,np.eye(nd))+W*N_*np.kron(np.outer(phi[iq],phi[iq]),A)
                me+=W*N_*np.kron(np.outer(phi[iq],phi[iq]),np.eye(nd))
            idx=np.arange((P+1)*nd)+e*P*nd; r,cc=np.meshgrid(idx,idx,indexing='ij')
            rows.append(r.ravel());cols.append(cc.ravel());ks.append(ke.ravel());ms.append(me.ravel())
        f=lambda v:sp.csr_matrix((np.concatenate(v),(np.concatenate(rows),np.concatenate(cols))),shape=(n_n*nd,)*2)
        Km,Mm=f(ks),f(ms)
        # boundary: keep kernel of singular residue
        blocks=[]
        for ch in (1e-4,np.pi-1e-4):
            N_,a,bb,A,_=Amat(ch,j); w,v=np.linalg.eigh(A*a*a); blocks.append(v[:,w<1e-3])
        Q=sp.block_diag([sp.csr_matrix(blocks[0]),sp.identity((n_n-2)*nd),sp.csr_matrix(blocks[1])]).tocsr()
        Km=(Q.conj().T@Km@Q).tocsc(); Mm=(Q.conj().T@Mm@Q).tocsc(); Km=(Km+Km.conj().T)/2
        ev=np.sort(sla.eigsh(Km,k=10,M=Mm,sigma=-6.0,which='LM',return_eigenvectors=False))
        print('j',j,np.round(ev,6),flush=True)
