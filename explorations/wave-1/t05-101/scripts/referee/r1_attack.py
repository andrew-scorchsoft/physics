"""Referee's own attack on T05-101, written before opening PROOF.md.
rho' = -i[H,rho] + sum (L rho L+ - {L+L,rho}/2). Row-major vec: A rho B -> kron(A,B^T).
A tick is an eigenvalue -G + i*W. Quoted limit: G >= sqrt(w^2 - W^2)  (= w sqrt(2e-e^2))."""
import numpy as np
rng=np.random.default_rng(101)
def gen(H,Ls):
    d=len(H);I=np.eye(d);M=-1j*(np.kron(H,I)-np.kron(I,H.T))
    for L in Ls:
        K=L.conj().T@L
        M=M+np.kron(L,L.conj())-.5*(np.kron(K,I)+np.kron(I,K.T))
    return M
def cg(*s): return rng.normal(size=s)+1j*rng.normal(size=s)
def herm(d): A=cg(d,d);return (A+A.conj().T)/2
sz=np.diag([1.,-1]).astype(complex)
print("A. two levels, H=w sz/2, w=1: min of G/sqrt(w^2-W^2) over slowed ticks")
for name in ["hermitian","general traceless","general, trace kept in the jump"]:
    best=9;fast=0
    for t in range(40000):
        n=rng.integers(1,4);Ls=[]
        for _ in range(n):
            s=10**rng.uniform(-1.5,.5)
            if name=="hermitian": L=herm(2)
            else:
                L=cg(2,2)*np.array([[10**rng.uniform(-2,0),10**rng.uniform(-2,0)],[1,1]])
                if name.startswith("general t"): L=L-np.trace(L)/2*np.eye(2)
            Ls.append(s*L)
        ev=np.linalg.eigvals(gen(sz/2,Ls));z=ev[np.argmax(ev.imag)]
        if z.imag>1+1e-9: fast+=1
        if 1e-3<z.imag<1-1e-6: best=min(best,-z.real/np.sqrt(1-z.imag**2))
    print(f"   {name:34s} {best:.5f}   sped-up cases {fast}")
print("B. two levels, positive but NOT completely positive (Bloch matrix wJ-G, G>=0)")
J=np.zeros((3,3));J[0,1]=-1;J[1,0]=1
for cp in (0,1):
    best=9
    for t in range(60000):
        g=10**rng.uniform(-3,1)*rng.dirichlet([.3]*3)
        if cp and 2*g.max()>g.sum(): continue
        Q=np.linalg.qr(rng.normal(size=(3,3)))[0]
        ev=np.linalg.eigvals(J-Q@np.diag(g)@Q.T);z=ev[np.argmax(ev.imag)]
        if 1e-3<z.imag<1-1e-6: best=min(best,-z.real/np.sqrt(1-z.imag**2))
    print("   CP imposed" if cp else "   positivity only",f"{best:.5f}")
print("C. three levels, ONE frequency: energies 0,0,1; Hermitian projector watched at rate k")
th=.3;u=np.array([0,np.sin(th),0])+np.array([0,0,0])
H=np.diag([0,0,1.]).astype(complex);q=np.array([0,np.cos(th),np.sin(th)]);Q=np.outer(q,q).astype(complex)
# q is mostly the spare ground state; the watched pair is |g> and sin|s>-cos|e>, with energy cos^2(th)
e=np.sin(th)**2
print(f"   predicted slowed frequency 1-e with e={e:.5f}; limit says G >= {np.sqrt(2*e-e*e):.4f}")
for k in (1,10,100,1000,1e4):
    ev=np.linalg.eigvals(gen(H,[np.sqrt(k)*Q]))
    s=ev[ev.imag>1e-3]; s=s[np.argsort(-s.real)]
    print(f"   k={k:7.0f}  ticks (rate, freq):",[(round(-z.real,6),round(z.imag,6)) for z in s[:3]])
