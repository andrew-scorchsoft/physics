"""Rebuild the first-order map of two few-level systems coupled to a quantum bath in its vacuum.
Checks, by full unitary evolution (no perturbation theory) against the formula in REPORT.md:
 a) the cross part K_12 = n + i h, h+q = -F_21^*, h-q = -F_12;  b) the sign n(P) = -i q(P) for P > 0;
 c) K_ii is NOT (1/2)Sum V^+V + (i/2) h{T,T}: there is a further term made from the noise n and [T(x),T(y)];
 d) dropping that term lets signals out of the light cone;  e) reading BREAK.md's sign literally gives a law for T_1 - T_2."""
import numpy as np
import sys
rng=np.random.default_rng(1)
def herm(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return (a+a.conj().T)/2
d1,d2=2,3
E1=np.array([0,1.1]); E2=np.array([0,0.8,1.9])
T1=np.kron(herm(d1),np.eye(d2)); T2=np.kron(np.eye(d1),herm(d2))
E=(E1[:,None]+E2[None,:]).ravel(); D=d1*d2
modes=[0.7,1.3]; g=[1.0,0.8]
tt=np.linspace(-7,7,int(sys.argv[1]) if len(sys.argv)>1 else 561); dt=tt[1]-tt[0]
f=lambda t: np.exp(-t**2/6)
def ip(A,t): p=np.exp(1j*E*t); return p[:,None]*A*p.conj()[None,:]
A1=np.array([ip(T1,t) for t in tt]); A2=np.array([ip(T2,t) for t in tt])
# full evolution, bath truncated at 2 quanta per mode (exact to second order)
nb=3; a=np.diag(np.sqrt(np.arange(1,nb)),1); I=np.eye(nb)
ops=[np.kron(a,I),np.kron(I,a)]
def X(t): 
    s=0
    for w,c,o in zip(modes,g,ops): s=s+np.sqrt(c)*(o*np.exp(-1j*w*t)+o.conj().T*np.exp(1j*w*t))
    return s
def full(eps):
    U=np.eye(D*nb*nb,dtype=complex)
    for k,t in enumerate(tt):
        H=eps*f(t)*np.kron(A1[k]+A2[k],X(t))
        w,v=np.linalg.eigh(H); U=(v*np.exp(-1j*w*dt))@v.conj().T@U
    U=U.reshape(D,nb*nb,D,nb*nb)[:,:,:,0]     # Kraus operators, bath starts empty
    return U
def Lfull(rho,eps=float(sys.argv[2]) if len(sys.argv)>2 else 0.004):
    U=full(eps); out=np.einsum('aib,bc,dic->ad',U,rho,U.conj())
    return (out-rho)/eps**2
r=herm(D); r=r@r.conj().T; rho=(r/np.trace(r)).astype(complex)
exact=Lfull(rho)
# kernels: W(t)=Sum c e^{-iwt}; M(x-y)=W(y-x); M=n+iq
tau=tt[:,None]-tt[None,:]
W=sum(c*np.exp(-1j*w*tau) for w,c in zip(modes,g)); M=W.T
ff=f(tt)[:,None]*f(tt)[None,:]*dt*dt
n,q=M.real,M.imag
th=(tau>0)+0.5*(tau==0)
F=2*th*W.imag*(-1)          # phi = F*T with H=-phi T;  F_ret = i theta <[X,X]> ; sign fixed below
Fr=1j*th*(W-W.conj()); assert np.allclose(Fr.imag,0); Fr=Fr.real   # delta<X>(x) from H=-X T
# in our H=+X T the induced field felt as H=-phi T is phi = Fr*T with the same sign squared -> +
Fxy=Fr
h=-(Fxy+Fxy.T)/2; q2=(Fxy-Fxy.T)/2     # h+q=-F21(y-x), h-q=-F12(x-y)
print("h+q=-F21^*, h-q=-F12 give q equal to Im M:",np.allclose(q2,q))
S1,S2=A1,A2
def dbl(k,A,B): return np.einsum('xy,xab,ybc->ac',k*ff,A,B,optimize=True)
def sand(k,A,B): return np.einsum('xy,xab,bc,ycd->ad',k*ff,A,rho,B,optimize=True)
jump=sum(sand(M,A,B) for A in(S1,S2) for B in (S1,S2))
Kto=dbl(th*W,S1+S2,S1+S2)              # time ordered
def app(j,K): return j-K@rho-rho@K.conj().T
print("time-ordered formula vs exact evolution     :",np.abs(app(jump,Kto)-exact).max(),"of",np.abs(exact).max())
K12=dbl(n+1j*h,S1,S2)
K12to=dbl(th*W,S1,S2)+dbl(th*W,S2,S1)
print("cross part K_12 = (n+ih) T1T2               :",np.abs(K12-K12to).max())
def Ksym(A): return 0.5*dbl(M.T,A,A)+0.5j*dbl(h,A,A)   # (1/2)Sum V^+V + (i/2) h T T (h is even)
def lamb(A): 
    k=n*(th-0.5); return dbl(k,A,A)                    # = (1/2) int theta n [T(x),T(y)], anti-Hermitian
for nme,A in(("1",S1),("2",S2)):
    K=dbl(th*W,A,A)
    print(f"K_{nme}{nme}: without noise term, error",np.abs(K-Ksym(A)).max(),"; with it",np.abs(K-Ksym(A)-lamb(A)).max())
# b) sign in momentum space, P>0 : M(P)=int e^{-iPt}M(t), T(P)=int e^{iPt}T(t) ADDS P
P=0.7; tg=np.linspace(-200,200,40001); win=np.exp(-tg**2/2/40**2); 
Mt=sum(c*np.exp(1j*w*tg) for w,c in zip(modes,g))
ft=lambda k,p: np.trapezoid(np.exp(-1j*p*tg)*k*win,tg)
nP,qP,MP,Mm=ft(Mt.real,P),ft(Mt.imag,P),ft(Mt,P),ft(Mt,-P)
# note M(t)=W(-t)=e^{+iwt} here, t=x0-y0; adding energy P goes with e^{iPx}=e^{-iP0 t}
ftE=lambda k,En: np.trapezoid(np.exp(1j*En*tg)*k*win,tg)
nP,qP,MP,Mm=[ftE(Mt.real,P),ftE(Mt.imag,P),ftE(Mt,P),ftE(Mt,-P)]
print("M(+P)=%.4f (kicks that add energy), M(-P)=%.4f"%(abs(MP),abs(Mm)))
print("n(P)/(i q(P)) = ",np.round(nP/(1j*qP),6)," so n = -i q, not +i q, in the no-entangling proof's convention")
Ft=1j*(tg>0)*(Mt.conj()-Mt); 
print("2 Im F(P) =",round(2*ftE(Ft,P).imag,3)," M(-P) =",round(Mm.real,3))
# d) causality. Matter with a strict light cone: a random brickwork circuit on 6 qubits.
#    x = (site 1, step 0), y = (site 2, step 2). O sits on site 0 at step 2: x is in its past, y is not (nor in its future).
#    Whether noise is on at y must not change <O>. n(x-y) = 1, h = q = 0 between x and y.
def haar(d):
    Q,R=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))); return Q*(np.diag(R)/abs(np.diag(R)))
N=6
def layer(off):
    U=np.eye(1); 
    k=0
    if off: U=np.eye(2); k=1
    while k+1<N: U=np.kron(U,haar(4)); k+=2
    if k<N: U=np.kron(U,np.eye(2))
    return U
u1,u2=layer(0),layer(1); Us=[np.eye(2**N),u1,u2@u1]
site=lambda A,k: np.kron(np.kron(np.eye(2**k),A),np.eye(2**(N-1-k)))
at=lambda A,k,s: Us[s].conj().T@site(A,k)@Us[s]
Tx,Ty,Ox=at(herm(2),1,0),at(herm(2),2,2),at(herm(2),0,2)
co=lambda A,B:A@B-B@A
print("circuit: |[Tx,O]|=%.2f (in the past), |[Ty,O]|=%.1e (not)"%(np.abs(co(Tx,Ox)).max(),np.abs(co(Ty,Ox)).max()))
jmp=Tx@Ox@Ty+Ty@Ox@Tx
Ks=0.5*(Tx@Ty+Ty@Tx); Kt=Ty@Tx              # symmetric against time ordered (y is later, so it stands on the left)
for nme,K in(("symmetric K",Ks),("time-ordered K",Kt)):
    print("  effect on O of switching on y, %s: %.3g"%(nme,np.abs(jmp-K.conj().T@Ox-Ox@K).max()))
# e) literal sign: flip M_12 only
Mflip=[[1,-1],[-1,1]]
print("BREAK sign: eigenvalues of [[M11,M12],[M21,M22]]/2ImF =",np.linalg.eigvalsh(np.array(Mflip))," i.e. emission by T1-T2")
