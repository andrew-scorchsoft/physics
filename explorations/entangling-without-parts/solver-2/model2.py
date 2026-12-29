"""Model 2: energy as the charge. Chain (outer vacuum) | clock A | link 1 | clock B | link 2 | (outer vacuum).
Constraint incl. field self-energy (shell binding): E1=H_A - (kap/2)E1^2,  E2-E1=H_B-(kap/2)(E2^2-E1^2).
Hence E2+(kap/2)E2^2 = H_A+H_B: the total energy (=Hamiltonian, a pure boundary term) is a function of both."""
import numpy as np, scipy.sparse as sp, itertools
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh
from common import neg
f=lambda h,k: h if k==0 else (np.sqrt(1+2*k*h)-1)/k
w=1.
def levels(k):
    ab=list(itertools.product((0,1),(0,1)));E1=np.array([f(w*a,k) for a,b in ab]);E2=np.array([f(w*(a+b),k) for a,b in ab]);return E1,E2
def kernel(k,g1,g2,t):
    E1,E2=levels(k);d=lambda x:x[:,None]-x
    return .25*np.exp(-1j*t*d(E2)-.5*t*(g1*d(E1)**2+g2*d(E2)**2))
def kinematic(k,g1,g2,t):
    """method B: A x L1 x B x L2 with link registers, local couplings, Gauss checked, Lindblad via expm_multiply"""
    v1=sorted(set(np.round(levels(k)[0],12)));v2=sorted(set(np.round(levels(k)[1],12)));n1,n2=len(v1),len(v2)
    I=[sp.identity(m) for m in (2,n1,2,n2)]
    def op(i,D): 
        L=list(I);L[i]=sp.diags(D);o=L[0]
        for x in L[1:]: o=sp.kron(o,x)
        return o.tocsr()
    HA=op(0,[0,w]);HB=op(2,[0,w]);e1=op(1,v1);e2=op(3,v2)
    C1=e1+k/2*e1@e1-HA;C2=e2+k/2*e2@e2-e1-k/2*e1@e1-HB
    dim=4*n1*n2;ok=np.where((abs(C1.diagonal())<1e-9)&(abs(C2.diagonal())<1e-9))[0];assert len(ok)==4
    psi=np.zeros(dim,complex);psi[ok]=.5
    Id=sp.identity(dim);G=-1j*(sp.kron(e2,Id)-sp.kron(Id,e2))
    for g,L in ((g1,e1),(g2,e2)): G=G+g*(sp.kron(L,L)-.5*sp.kron(L@L,Id)-.5*sp.kron(Id,L@L))
    r=expm_multiply(G.tocsr()*t,np.outer(psi,psi.conj()).ravel()).reshape(dim,dim)
    assert abs(np.trace(C1@r))+abs(np.trace(C2@r))+abs(np.trace((C1@C1)@r))<1e-8
    return r[np.ix_(ok,ok)],r,(n1,n2)
def thr(k,g2):
    """smallest g1 making the partial-transposed generator conditionally positive (exact criterion for short times)"""
    E1,E2=levels(k);d=lambda x:x[:,None]-x
    V=np.array([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])/2.
    def ok(g1):
        K=-1j*d(E2)-.5*(g1*d(E1)**2+g2*d(E2)**2);KT=K.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
        return np.linalg.eigvalsh(V@KT@V.T)[0]>=-1e-12
    if not ok(1e6): return np.inf
    lo,hi=0,1e6
    for _ in range(80):
        m=(lo+hi)/2
        if ok(m): hi=m
        else: lo=m
    return hi
if __name__=="__main__":
    print("k g1 g2 t | reduced kernel, kinematic")
    for a in ((.3,0,0,6.),(.3,.05,0,6.),(.3,0,.05,6.),(.3,.1,.1,3.),(.3,2,2,3.)):
        x=kernel(*a);y,_,_=kinematic(*a);print(a,"%.6f %.6f"%(neg(x,2,2),neg(y,2,2)))
    print("cross coupling chi=E2(11)-E2(10)-E2(01)+E2(00);  threshold g1*g2 against (chi)^2  [energies 0/1: J=chi/4 on +-1 operators]")
    for k in (.01,.1,.3):
        E1,E2=levels(k);chi=E2[3]-E2[2]-E2[1]+E2[0]
        for g2 in (.03,.1,.3,1.,3.): print("  kappa=%g chi=%.5f gamma2=%g  g1*=%.5g  g1*g2/chi^2=%.4f"%(k,chi,g2,thr(k,g2),thr(k,g2)*g2/chi**2))
    print("link 1 read out at rate g1: clock A's contrast 2|<0|rho_A|1>| at t=1:",[(g,round(2*abs(np.trace(kernel(.3,g,0,1.).reshape(2,2,2,2),axis1=1,axis2=3)[0,1]),4)) for g in (0,1,10,100)])
    print("one-shot reading of outer mass E2, kappa=0 / 0.3 : conditional negativity of dressed clocks")
    for k in (0.,.3):
        E2=np.round(levels(k)[1],9);print("  ",k,sum(neg(np.outer(.5*(E2==m),.5*(E2==m)),2,2) for m in set(E2)))
    # noncommuting local energies
    X=np.array([[0,1.],[1,0]]);Z=np.diag([1.,-1]);
    def site(o,i,n): 
        m=np.eye(1)
        for j in range(n): m=np.kron(m,o if j==i else np.eye(2))
        return m
    print("\nlocal constraints E_l=H_{<=l} with commuting link registers: total dim of joint eigenspaces (physical states) / dim H")
    for n in (3,4,5,6):
        for J,lab in ((0.,"no coupling"),(1.,"coupled")):
            h=[-.7*site(X,i,n)+.31*site(Z,i,n)-(J*site(Z,i,n)@site(Z,i+1,n) if i<n-1 else 0) for i in range(n)]
            Hc=[sum(h[:i+1]) for i in range(n)]
            # recursive joint diagonalisation: subspace W, keep eigenvectors v of P H P with zero leakage
            spaces=[np.eye(2**n)]
            for H in Hc:
                new=[]
                for W in spaces:
                    # largest H-invariant part of W: ker of leakage iterated
                    U=W
                    while U.shape[1]:
                        Lk=H@U-U@(U.T@H@U);u,s_,vt=np.linalg.svd(Lk,full_matrices=True);r=(s_>1e-9).sum()
                        if r==0: break
                        U=np.linalg.qr(U@vt[r:].T)[0]
                    if not U.shape[1]: continue
                    e,q=eigh(U.T@H@U);i=0
                    while i<len(e):
                        j=i
                        while j<len(e) and e[j]-e[i]<1e-8:j+=1
                        new.append(U@q[:,i:j]);i=j
                spaces=new
            print("  n=%d %-11s %d / %d   max|[h1,h2]|=%.2f"%(n,lab,sum(W.shape[1] for W in spaces),2**n,np.abs(h[0]@h[1]-h[1]@h[0]).max()))
    # residual inequalities
    rng=np.random.default_rng(0);worst=9;x=np.linspace(-6,7,1500)
    for _ in range(2000):
        P=[sum(rng.random()*np.exp(-(x-rng.uniform(-2,3))**2/rng.uniform(.001,2)) for _ in range(3)) for _ in range(2)];P=[p/p.sum() for p in P]
        V=np.sqrt(P[0]*P[1]).sum();s=np.sqrt((P[0]*x**2).sum())+np.sqrt((P[1]*(x-1)**2).sum());worst=min(worst,s/V)
    print("\nvisibility inequality (s0+s1)/(V*Delta) min over 2000 random records: %.4f (bound 1)"%worst)
    for r in (.3,.8,.99):  # saturating two-point records, u=r/2
        u=r/2;pp=(1-r)/2;y=np.array([.5+u,.5-u]);P0=np.array([pp,1-pp]);P1=P0[::-1];V=np.sqrt(P0*P1).sum()
        print("  two-point record r=%.2f: V=%.4f  s0+s1=%.4f"%(r,V,np.sqrt((P0*y**2).sum())+np.sqrt((P1*(y-1)**2).sum())))
