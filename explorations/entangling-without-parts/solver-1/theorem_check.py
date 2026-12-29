"""Random and adversarial tests of the bounds (hbar=1). A,B qubits, mediator C of dimension nc. Pure product start.
T1: abelian family f_i = W (1x1xdiag) W^+, D = sum of ||coef||*||f-f0||*T, claim C(rho_AB) <= sin 2D.
T2: one operator each side, commuting f,g; f0 = average over lab unitaries; claim C <= sin 2(D_A+D_B+D_A D_B).
L : ||[fbar,gbar]|| <= 2||f-fbar|| ||g-gbar||  when [f,g]=0."""
import numpy as np, scipy.linalg as sl
rng=np.random.default_rng(1); nc=4; n=4*nc
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);I2=np.eye(2);IC=np.eye(nc)
def herm(m): a=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)); a=a+a.conj().T; return a/np.linalg.norm(a,2)
kr=lambda a,b,c:np.kron(np.kron(a,b),c); nm=lambda a:np.linalg.norm(a,2); jor=lambda a,b:(a@b+b@a)/2
def avg(f): f=f.reshape(4,nc,4,nc); return np.kron(np.eye(4),np.einsum('iaib->ab',f)/4)
def conc(r):
    y=np.kron(Y,Y); w=np.sqrt(np.abs(np.sort(np.linalg.eigvals(r@y@r.conj()@y).real)[::-1])); return max(0,w[0]-w[1:].sum())
def ket(m): v=rng.normal(size=m)+1j*rng.normal(size=m); return v/np.linalg.norm(v)
def run(H,T):
    p=np.kron(np.kron(ket(2),ket(2)),ket(nc)); p=sl.expm(-1j*H*T)@p; m=p.reshape(4,nc); return conc(m@m.conj().T)
b=lambda D:np.sin(2*D) if D<np.pi/4 else 1.
worst1=worst2=worstL=0; viol=0; used=0
for k in range(1500):
    eps=10**rng.uniform(-2.5,-.3); T=10**rng.uniform(-1,.8)
    W=sl.expm(1j*eps*herm(n)); fam=[np.diag(rng.uniform(-1,1,nc)) for _ in range(4)]
    F=[W@kr(I2,I2,f)@W.conj().T for f in fam]; F0=[kr(I2,I2,f) for f in fam]
    a=[kr(herm(2),I2,IC) for _ in range(2)]; bb=[kr(I2,herm(2),IC) for _ in range(2)]
    K=kr(herm(2),I2,IC)+kr(I2,herm(2),IC)
    H=K+jor(a[0],F[0])+jor(a[1],F[1])+jor(bb[0],F[2])+jor(bb[1],F[3])
    D=T*sum(nm(F[i]-F0[i]) for i in range(4)); c=run(H,T)
    if D<np.pi/4: used+=1; worst1=max(worst1,c/b(D)); viol+=c>b(D)+1e-6
    f,g=F[0],F[2]; fb,gb=avg(f),avg(g); worstL=max(worstL,nm(fb@gb-gb@fb)/(2*nm(f-fb)*nm(g-gb)))
    DA,DB=T*nm(f-fb),T*nm(g-gb); D=DA+DB+DA*DB; c=run(K+jor(a[0],f)+jor(bb[0],g),T)
    if D<np.pi/4: worst2=max(worst2,c/b(D)); viol+=c>b(D)+1e-6
print("random: cases with D<pi/4",used,"violations",viol,"max C/bound T1",round(worst1,3),"T2",round(worst2,3),"lemma ratio",round(worstL,3))
# reduced Newton/Coulomb: H=(phi/4) Z Z as  b=Z_B, f=potential at B = c0 + (phi/4) Z_A. labs commute exactly, {f} abelian.
print("reduced Newton theory:  phi   C(exact)   sin 2D with D=phi/4   lab-lab commutator")
for phi in [.1,.2512,1.,2.,3.1415]:
    H=phi/4*np.kron(Z,Z); p=sl.expm(-1j*H)@np.ones(4)/2; print(f"   {phi:.4f}  {conc(np.outer(p,p.conj())):.6f}  {np.sin(phi/2):.6f}   0")
# is it the lab-mediator failure? commutator of A's flip with B's kick
U=kr(X,I2,IC)[::nc,::nc]; Bk=sl.expm(-1j*1.0/4*np.kron(Z,Z))
print("group commutator of A flip with B-side evolution (phi=1): eigenphases",np.round(np.angle(np.linalg.eigvals(U@Bk@U@Bk.conj().T)),4))
