"""Test the exact inequality
   |Tr a_g a_h L(|psi><0|)|^2 <= <n_h>_{L(vac)} * <1+n_g>_{L(psi)}   (PPT maps L: species 2 -> species 1)
on random entanglement-breaking maps, on an entangling unitary (must be able to fail),
and on the 'rare and violent' family that saturates it."""
import numpy as np
rng=np.random.default_rng(1)
def ann(n):
    return np.diag(np.sqrt(np.arange(1,n)),1).astype(complex)
N=7; sup=5                      # Fock cutoff; states only use levels < sup so a a^dag is exact
a=ann(N); I=np.eye(N); g=np.kron(a,I); h=np.kron(I,a)
P=np.diag((np.arange(N)<sup).astype(float)); PP=np.kron(P,P)
nh=h.conj().T@h; ggd=g@g.conj().T
def rstate():
    r=rng.integers(1,3); w=rng.normal(size=(N*N,r))+1j*rng.normal(size=(N*N,r))
    lev=np.add.outer(np.arange(N),np.arange(N)).ravel()
    w=PP@(w*np.exp(-rng.uniform(0,2)*lev)[:,None]); s=w@w.conj().T; return s/np.trace(s).real
def check(L):
    O=np.array([1,0,0]);S=np.array([0,1,0])
    C=np.trace(g@h@L(np.outer(S,O))); 
    return abs(C)**2, np.trace(nh@L(np.outer(O,O))).real*np.trace(ggd@L(np.outer(S,S))).real
worst=0
for t in range(4000):
    K=rng.integers(1,5); G=[rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)) for _ in range(K)]
    S=sum(x.conj().T@x for x in G); w,v=np.linalg.eigh(S); R=v@np.diag(w**-.5)@v.conj().T
    E=[R@x.conj().T@x@R for x in G]; s=[rstate() for _ in range(K)]
    l,r=check(lambda X:sum(np.trace(e@X)*q for e,q in zip(E,s))); worst=max(worst,l/r)
print("random entanglement-breaking maps: max LHS/RHS =",round(worst,4),"(must be <=1)")
vac=np.zeros(N*N,complex);vac[0]=1; pair=(g.conj().T@h.conj().T@vac)
V=np.zeros((N*N,3),complex);V[:,0]=vac;V[:,1]=pair;V[:,2]=g.conj().T@vac
print("coherent transfer (entangling) LHS, RHS =",check(lambda X:V@X@V.conj().T),"-> inequality fails, as it should")
print("\nviolent family: click with prob p in vacuum and A in psi, effect |v><v|, v=(sqrt p, sqrt A);")
print("a click displaces mode g=h by +-alpha.  C=sqrt(pA)alpha^2 held at 0.1, A=0.1")
print("   p        <N>_vac    <N^2>-type p*alpha^4   <n>_psi      C^2/(<n>_vac(1+n_psi))")
A=.1;C=.1
for p in 10.**-np.arange(1,13,2):
    al2=C/np.sqrt(p*A); print(f"{p:8.0e} {p*al2:11.3e} {p*al2**2:11.3e} {A*al2:15.3e} {C**2/(p*al2*(1+A*al2)):15.3f}")
