"""Why an ordinary quantum interaction isn't caught, and exactly where 'can't entangle' is used."""
import numpy as np
from scipy.linalg import expm
ann=lambda n: np.diag(np.sqrt(np.arange(1,n)),1)
print("A. Two equal-mass fields that mix (a relativistic, unitary law). Per mode a beam splitter a1 -> cos a1 + sin a2.")
print("   Species 1 stays dark, response r = sin(theta). Then add classical noise: random shifts of a1 with <n> = n_c.")
c=16; a=ann(c); n=a.T@a; th=.4; r=np.sin(th)
def noisy(blocks,nc):
    # average over random displacements = additive Gaussian noise: compose loss-free classical noise by quadrature on |alpha|, phases
    if nc==0: return blocks
    x,w=np.polynomial.laguerre.laggauss(24); out=[0*b for b in blocks]; M=32
    for xi,wi in zip(x,w):
        if wi<1e-14: continue
        for j in range(M):
            al=np.sqrt(nc*xi)*np.exp(2j*np.pi*j/M); D=expm(al*a.T-np.conj(al)*a)
            out=[o+wi/M*D@b@D.conj().T for o,b in zip(out,blocks)]
    return out
def blocks():
    v0=np.zeros(c);v0[0]=1;v1=np.zeros(c);v1[1]=1
    P=np.outer(v0,v0)+0j; R=np.sin(th)*np.outer(v1,v0)+0j       # L(|1><0|): a2^+ -> sin a1^+ + cos(lost)
    Q=np.sin(th)**2*np.outer(v1,v1)+np.cos(th)**2*np.outer(v0,v0)+0j; return [P,R,Q]
print("   n_c/r^2   n(vac)    |Tr a L(|psi><O|)|^2   least eigenvalue of the partial transpose (qubit helper)")
for f in (0,.25,.5,.9,1.,1.1,2.):
    P,R,Q=noisy(blocks(),f*r*r); T=np.block([[P,R],[R.conj().T,Q]])/2
    print(f"   {f:5.2f}   {np.trace(n@P).real:.5f}     {abs(np.trace(a@R))**2:.5f}              {np.linalg.eigvalsh(T)[0]:+.2e}")
print("   The inequality n(vac) >= r^2 fails exactly while a qubit can still get entangled. The full vacuum glow of a law that")
print("   just can't entangle is r^2 at every momentum, so mixing two fields by classical means would glow without limit.")
print("\nB. The pair law that needs the assumption: psi = one quantum (or pair) of species 2, turned into a pair of species 1")
a=ann(4);I=np.eye(4);g=np.kron(a,I);h=np.kron(I,a);C=ann(2)
H=np.kron(g.T@h.T,C)+np.kron(g@h,C.T)
for th in (.1,.5,np.pi/2):
    U=expm(-1j*th*H); e=np.eye(2); vac=np.zeros(16);vac[0]=1
    def L(k,b): x=U@np.kron(vac,e[k]); y=U@np.kron(vac,e[b]); X=np.outer(x,y.conj()).reshape(16,2,16,2); return np.einsum('iaja->ij',X)
    P,R,Q=L(0,0),L(1,0),L(1,1)
    lhs=abs(np.trace(g@h@R))**2; pt=np.linalg.eigvalsh(np.block([[P,R],[R.conj().T,Q]])/2)[0]
    qm=np.linalg.eigvalsh(np.block([[P,R.conj().T],[R,Q]])/2)[0]
    print(f"   angle {th:.3f}: response^2 {lhs:.4f}, n_h(vac) {np.trace(h.T@h@P).real:.1e}, bound {np.trace(h.T@h@P).real*(1+np.trace(g.T@g@Q).real):.1e}, least eig: QM order {qm:+.1e}, transposed {pt:+.3f}")
print("\nC. The swap, without a helper: products stay products, but")
print("   response^2 = 1 and n(vac) = 0. With a qubit beside species 2 the output is a Bell pair, least eigenvalue -0.5:")
P=np.diag([1.,0]);Q=np.diag([0,1.]);R=np.array([[0,0],[1.,0]]); print("  ",np.round(np.linalg.eigvalsh(np.block([[P,R],[R.T,Q]])/2),3))
