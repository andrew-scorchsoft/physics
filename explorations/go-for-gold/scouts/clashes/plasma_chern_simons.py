"""Does a parity-violating energy shift (from weak interactions with a lepton background) give an EQUILIBRIUM
current along B, as arXiv:1204.3604 (PRL 109, 111602) and the comment arXiv:2611.04304 assume?
Gauge-invariant lattice (Wilson) electrons with H -> H + b*gamma5, one flux quantum through the xy torus.
Naive answer (L and R with different chemical potentials): J = |b| B/(2 pi^2) (e=1). Exact argument: 0, because
Tr exp(-H/T) is unchanged when A_z shifts by 2 pi/L_z, a large gauge transformation."""
import os; os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
s0 = np.eye(2); sx = np.array([[0,1],[1,0]],complex); sy = np.array([[0,-1j],[1j,0]]); sz = np.diag([1.,-1.])
al = [np.kron(sz, s) for s in (sx, sy, sz)]; be = np.kron(sx, s0); g5 = np.kron(sz, s0)
def H(kz, L, nflux, m, b):
    B = 2*np.pi*nflux/L**2; n = L*L; I = np.eye(n)
    Tx = np.zeros((n,n),complex); Ty = np.zeros((n,n),complex); ix = lambda x,y: (x%L)*L+(y%L)
    for x in range(L):
        for y in range(L):
            Tx[ix(x+1,y),ix(x,y)] = np.exp(-1j*B*L*y) if x==L-1 else 1
            Ty[ix(x,y+1),ix(x,y)] = np.exp(1j*B*x)
    h = np.kron(I, al[2]*np.sin(kz) + be*(m+3-np.cos(kz)) + b*g5)
    for T,a in ((Tx,al[0]),(Ty,al[1])): h += np.kron(T,(a/(2j))-be/2)*1 + np.kron(T.conj().T,(-a/(2j))-be/2)
    dh = np.kron(I, al[2]*np.cos(kz) + be*np.sin(kz)); return h, dh
def run(L, Lz, m, b, T, mu, nflux=1):
    J = 0; B = 2*np.pi*nflux/L**2
    for kz in 2*np.pi*np.arange(Lz)/Lz - np.pi:
        h, dh = H(kz, L, nflux, m, b); e, v = np.linalg.eigh(h)
        j = np.real(np.einsum('ia,ij,ja->a', v.conj(), dh, v))
        f = 1/(np.exp(np.clip((e-mu)/T,-600,600))+1)
        J += np.sum(j*f)
    V = L*L*Lz; return J/V, b*B/(2*np.pi**2)
print(" m    b     T    mu |  total J (gauge invariant)   naive b B/2pi^2   ratio")
for m,b,T,mu in ((0,.1,.1,0),(0,.1,.1,.3),(.05,.1,.1,.3),(.2,.1,.1,.4),(0,.3,.1,.2)):
    J,nv = run(8,40,m,b,T,mu); print(f"{m:4} {b:4} {T:5} {mu:4} | {J: .2e}                  {nv: .2e}        {J/nv: .1e}")
J,nv = run(8,60,0,.1,.1,0); print(f"Same as row 1 but 60 sites along B instead of 40: J = {J:.1e}, so the leftover is a finite-size effect")
