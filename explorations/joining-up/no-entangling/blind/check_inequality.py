"""Exact small-system checks of the inequalities in REPORT.md.  Needs numpy, scipy."""
import numpy as np
from scipy.linalg import expm, eigvalsh, sqrtm
rng=np.random.default_rng(7)
def rc(*s): return rng.normal(size=s)+1j*rng.normal(size=s)
dag=lambda A:A.conj().T

# ---------- A. exact theorem, random maps from (species 1, species 2) ----------
# joint map given by product Kraus operators A_k x B_k (separable, so never entangles)
def kraus_channel(d,n,sep):
    if sep: Ks=[np.kron(rc(d,d),rc(d,d)) for _ in range(n)]
    else:   Ks=[rc(d*d,d*d) for _ in range(n)]
    S=sum(dag(K)@K for K in Ks)
    # make it trace non-increasing, then complete with a separable measure-and-prepare rest
    c=1/eigvalsh(S)[-1]*0.999
    return [K*np.sqrt(c) for K in Ks], np.eye(d*d)-c*S
def Estar(Ks,X,d,rest,prep):
    """dual map B(H1)->B(H2), species 1 starting in |0>"""
    XX=np.kron(X,np.eye(d)); O=sum(dag(K)@XX@K for K in Ks)+np.trace(prep@X)*rest
    v=np.zeros((d,1)); v[0]=1; V=np.kron(v,np.eye(d)); return dag(V)@O@V
def testA():
    d=3; worst=[1e9,1e9]; viol=0
    for t in range(4000):
        for j,sep in enumerate((True,False)):
            Ks,rest=kraus_channel(d,1 if t%2 else 3,sep)
            if not sep: # near-swap: strongly transmitting
                U=np.eye(9).reshape(3,3,3,3).transpose(1,0,2,3).reshape(9,9)
                Ks=[expm(1j*0.15*(lambda h:h+dag(h))(rc(9,9)))@U]; rest=np.zeros((9,9))
            p=rc(d,1); prep=p@dag(p)/np.vdot(p,p).real
            X=rc(d,d)
            M=Estar(Ks,X,d,rest,prep); N=Estar(Ks,dag(X)@X,d,rest,prep)
            m=eigvalsh(N-M@dag(M))[0]           # transposed Schwarz
            assert eigvalsh(N-dag(M)@M)[0]>-1e-9  # ordinary Schwarz always holds
            worst[j]=min(worst[j],m); viol+= (j==1 and m<-1e-9)
    print("A. transposed Schwarz, min eigenvalue: separable maps %.2e (must be >=0); entangling maps %.2f, violated in %d/4000"%(worst[0],worst[1],viol))
    # note: a joint separable map has rest POVM element that may be non-separable only as a POVM; output is a fixed state
testA()

# ---------- B. Markov generator, two qubits + two reference qubits ----------
sp=np.array([[0,0],[1,0]],complex); sm=sp.T; I=np.eye(2)   # |0>=vacuum
s1p,s2p=np.kron(sp,I),np.kron(I,sp); s1m,s2m=dag(s1p),dag(s2p)
def kernels(F12,F21,N12,k1,k2,g1,g2):
    """k=K(p) creation, K(-p)=k+2g.  returns Kup, Kdn, J"""
    a3=N12-0.5j*(F12-np.conj(F21)); d21=N12+0.5j*(F12-np.conj(F21))
    up=np.array([[k1,a3],[np.conj(a3),k2]]); dn=np.array([[k1+2*g1,np.conj(d21)],[d21,k2+2*g2]])
    return up,dn,(F12+np.conj(F21))/2
def lindblad(up,dn,J):
    D=4; Id=np.eye(D); L=0
    H=J*s1p@s2m+np.conj(J)*s1m@s2p
    L=-1j*(np.kron(H,Id)-np.kron(Id,H.T))
    for K,A in((up,(s1p,s2p)),(dn,(s1m,s2m))):
        for i in range(2):
            for j in range(2):
                G=dag(A[j])@A[i]
                L=L+K[i,j]*(np.kron(A[i],A[j].conj())-.5*np.kron(G,Id)-.5*np.kron(Id,G.T))
    return L
def choi(S): # S acts on row-major vec; returns C[(out,in),(out',in')]
    return S.reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16)
def pt2(C): # transpose species 2 output and its reference
    T=C.reshape([2]*8); return T.transpose(0,5,2,7,4,1,6,3).reshape(16,16)
def margins(F12,F21,N12,k1,k2,g1,g2):
    q1,q2=k1+2*g1,k2+2*g2; s=(F12+np.conj(F21))/2; m=(F12-np.conj(F21))/2
    cp=min(k1*k2-abs(N12-1j*m)**2,q1*q2-abs(N12+1j*m)**2,k1,k2,q1,q2)
    pp=min(k1*q2-abs(N12+1j*s)**2,q1*k2-abs(N12-1j*s)**2)
    return cp,pp
def testB(n=1500,t=1e-4):
    bad=used=ent=0; law=0
    while used<n:
        F12,F21,N12=rc(3)*rng.uniform(0,1,3); k1,k2=rng.uniform(0,2,2); g1,g2=rng.uniform(0,1.5,2)
        if rng.random()<.3: F21=0
        cp,pp=margins(F12,F21,N12,k1,k2,g1,g2)
        if cp<1e-3 or abs(pp)<5e-2: continue
        L=lindblad(*kernels(F12,F21,N12,k1,k2,g1,g2)); S=expm(L*t); C=choi(S)
        assert eigvalsh(C)[0]>-1e-12
        neg=eigvalsh(pt2(C))[0]< -1e-10
        bad+= neg!=(pp<0); ent+=neg; used+=1
        # mean law: d<sigma1^->/dt from |0>_1 and coherence |1><0| of 2
        r=np.kron(np.diag([1,0]),np.array([[0,0],[1,0]])); out=(L@r.reshape(-1)).reshape(4,4)
        law=max(law,abs(np.trace(s1m@out)-(-1j*F12)))
        # creation rate from vacuum
        r=np.zeros((4,4),complex); r[0,0]=1; out=(L@r.reshape(-1)).reshape(4,4)
        law=max(law,abs(np.trace(s1p@s1m@out)-k1))
    print("B. two qubits+refs: partial-transpose sign vs inequalities (1),(2): %d mismatches in %d (%d entangling); mean-law/creation-rate error %.1e"%(bad,used,ent,law))
testB()

# ---------- C. smallest creation rate allowed, optimising over cross-noise N12 ----------
def ok(F12,F21,k1,k2,g1,g2):
    """does some N12 satisfy all four discs?  centres/radii in complex plane"""
    q1,q2=k1+2*g1,k2+2*g2; s=(F12+np.conj(F21))/2; m=(F12-np.conj(F21))/2
    c=np.array([-1j*s,1j*s,1j*m,-1j*m]); r=np.sqrt([k1*q2,q1*k2,k1*k2,q1*q2])
    P=list(c)
    for i in range(4):
        for j in range(i):
            d=abs(c[i]-c[j])
            if d<1e-14: continue
            if d>r[i]+r[j]+1e-12: return False,0
            a=(r[i]**2-r[j]**2+d*d)/2/d; h2=r[i]**2-a*a
            u=(c[j]-c[i])/d
            h=np.sqrt(max(h2,0)); P+= [c[i]+u*(a+1j*h),c[i]+u*(a-1j*h)]
    for z in P:
        if np.all(abs(z-c)<=r+1e-9): return True,z
    return False,0
def testC():
    worst=1e9; tight=0
    for _ in range(3000):
        F12,F21=rc(2); 
        if rng.random()<.5: F21=0
        k2=rng.uniform(0,2)*(rng.random()<.8); g1,g2=rng.uniform(0,2,2)
        if k2+g2<1e-3: continue
        lo,hi=0,1e6
        for _ in range(100):
            mid=(lo+hi)/2
            if ok(F12,F21,mid,k2,g1,g2)[0]: hi=mid
            else: lo=mid
        b=abs(F12)**2/(np.sqrt(k2)+np.sqrt(k2+2*g2))**2
        if hi>1e5: continue
        worst=min(worst,hi/b); tight+=hi/b<1+1e-4
    print("C. least K1(p) / bound |F12|^2/(sqrt K2(p)+sqrt K2(-p))^2: min ratio %.6f, bound attained in %d cases"%(worst,tight))
    F,ka=0.7,1.3   # zero-temperature monitoring of 2, feedback on 1
    k1=F*F/ka; o,z=ok(F,0,k1,0,1e-12,ka/2); print("   zero-T monitoring + feedback: K1(p)=F^2/kappa allowed:",o," 1%% less allowed:"%(), ok(F,0,k1*.99,0,1e-12,ka/2)[0])
testC()

# ---------- D. independent method: Gaussian modes with squeezed references ----------
def testD(n=1000,t=1e-6,r=0.8):
    Om2=np.array([[0,1],[-1,0]]); Om=np.kron(np.eye(4),Om2)      # order 1,2,R1,R2
    a=lambda i:(np.eye(8)[2*i]+1j*np.eye(8)[2*i+1])/np.sqrt(2)     # a_i = a(i).r
    c,s=np.cosh(2*r),np.sinh(2*r); Z=np.diag([1,-1]); V0=np.eye(8)*c
    for i in range(2):
        V0[2*i:2*i+2,4+2*i:6+2*i]=s*Z; V0[4+2*i:6+2*i,2*i:2*i+2]=s*Z
    P=np.diag([1,1,1,-1,1,1,1,-1]); bad=used=ent=0
    while used<n:
        F12,F21,N12=rc(3)*rng.uniform(0,1,3); k1,k2=rng.uniform(0,2,2); g1,g2=rng.uniform(0,1.5,2)
        cp,pp=margins(F12,F21,N12,k1,k2,g1,g2)
        if cp<1e-2 or abs(pp)<1e-1: continue
        up,dn,J=kernels(F12,F21,N12,k1,k2,g1,g2)
        G=np.outer(a(0).conj(),a(1))*J; Hq=G+G.T+(G+G.T).conj(); Hq=Hq.real
        CC=0
        for K,A in((up,[a(0).conj(),a(1).conj()]),(dn,[a(0),a(1)])):
            w,U=np.linalg.eigh(K)
            for e in range(2):
                l=np.sqrt(max(w[e],0))*(U[0,e]*A[0]+U[1,e]*A[1]); CC=CC+np.outer(l.conj(),l)
        Dr=Om@(Hq+CC.imag); Di=2*Om@CC.real@Om.T        # hbar=1, V=vacuum->identity
        V=V0+t*(Dr@V0+V0@Dr.T+Di)
        assert eigvalsh(V+1j*Om)[0]>-1e-9
        neg=eigvalsh(P@V@P+1j*Om)[0]< -1e-9
        bad+=neg!=(pp<0); ent+=neg; used+=1
    print("D. Gaussian modes+squeezed refs: %d mismatches in %d (%d entangling)"%(bad,used,ent))
testD()

# ---------- E. memory: 2 -> cavity -> homodyne -> feedback on 1, all traced; vs coherent version ----------
def testE():
    nc=4; c=np.diag(np.sqrt(np.arange(1,nc)),1).astype(complex); Ic=np.eye(nc)
    o1=lambda A:np.kron(np.kron(A,I),Ic); o2=lambda A:np.kron(np.kron(I,A),Ic); oc=np.kron(np.eye(4),c); D=4*nc; Id=np.eye(D)
    pre=lambda A:np.kron(A,Id); post=lambda A:np.kron(Id,A.T)
    def diss(l): G=dag(l)@l; return np.kron(l,l.conj())-.5*(pre(G)+post(G))
    def com(H): return -1j*(pre(H)-post(H))
    w=0.4; x1=o1(sp+sm)
    out=[]
    for name in("feedback","coherent"):
        worst=1e9
        for g,ka,lam in((1,.5,.3),(1,2,.6),(.6,1,1.)):
            L=com(w*(o1(sp@sm)+o2(sp@sm)+dag(oc)@oc)+g*(o2(sp)@oc+o2(sm)@dag(oc)))
            if name=="feedback":   # Wiseman-Milburn homodyne feedback, H=lam*I(t)*x1
                l=np.sqrt(ka)*oc; f=lam*x1
                L=L+diss(l-1j*f)+com(.5*(dag(l)@f+f@l))
            else: L=L+com(lam*(o1(sp)@oc+o1(sm)@dag(oc)))
            for t in(.5,1,2,4,8):
                S=expm(L*t)
                def E(r2):
                    r=np.kron(np.kron(np.diag([1,0]),r2),np.diag([1]+[0]*(nc-1)))
                    R=(S@r.astype(complex).reshape(-1)).reshape(2,2*nc,2,2*nc); return np.einsum('aibi->ab',R)
                M=E(np.array([[0,0],[1,0]]))[1,0]; Pv=E(np.diag([1,0]))[1,1].real; P0=E(np.diag([0,1]))[0,0].real
                worst=min(worst,Pv*P0-abs(M)**2)
        out.append(worst)
    print("E. with memory: min of P_vac(1 excited)*P(1 stays|2 excited)-|response|^2: monitored feedback %.4f, coherent mediator %.4f"%tuple(out))
testE()

# ---------- F. zero-temperature COMMON bath: no creation, purely dissipative response, but entangles ----------
g=1.; up=np.zeros((2,2)); dn=2*g*np.ones((2,2)); C=choi(expm(1e-3*lindblad(up,dn,0)))
print("F. common zero-T bath: creation 0, F12=%s, min PT eigenvalue/t = %.3f (negative = entangles)"%("-i*g",eigvalsh(pt2(C))[0]/1e-3))
