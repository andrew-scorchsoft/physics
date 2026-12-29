"""Counterexamples, the resonance bound, the work cycle, and the two R568 devices."""
import numpy as np
def expm(H,t): w,v=np.linalg.eigh(H); return (v*np.exp(-1j*w*t))@v.conj().T
sx=np.array([[0,1],[1,0]],complex); sz=np.diag([1.,-1]).astype(complex); I=np.eye(2)
c=lambda A,B: np.linalg.norm(A@B-B@A,2)
print("== C1 dressed conversion, environment qubit: h_a=sz, h_b=sx")
P=lambda i,d=2: np.diag([1. if k==i else 0 for k in range(d)]).astype(complex)
H=np.kron(P(0),sz)+np.kron(P(1),sx); V=(sx+sz)/2**.5
W=np.kron(np.array([[0,0],[1,0]]),V)+np.kron(np.array([[0,1],[0,0]]),V.conj().T)
print("  [W,H]=",round(c(W,H),14)," bare swap [sx x 1,H]=",round(c(np.kron(sx,I),H),3))
print("== C1' two charges g on one oscillator, bare energies offset by g^2/w. Two methods")
N=90; a=np.diag(np.sqrt(np.arange(1,N)),1).astype(complex); n=a.conj().T@a; om=1.; g=(0.,.8)
h=[om*n+gi*(a+a.conj().T)+gi**2/om*np.eye(N) for gi in g]
print("  low spectra (diagonalised):",*[np.round(np.linalg.eigvalsh(x)[:4],8) for x in h])
alpha=-g[1]/om; Disp=expm(1j*(alpha*a.conj().T-np.conj(alpha)*a),1.) 
d=(Disp@h[0]@Disp.conj().T-h[1])[:40,:40]; print("  displacement maps h_0 to h_1, error on low block %.1e"%np.linalg.norm(d,2))
v0=np.linalg.eigh(h[0])[1][:,0]; v1=np.linalg.eigh(h[1])[1][:,0]
print("  field <a+a^dag> held by each kind:",*[round((v.conj()@(a+a.conj().T)@v).real,6) for v in (v0,v1)])
print("== Resonance bound: |delta| <= 2k sqrt(1/p-1); evolve and compare")
k=.05
for de in (0,.02,.1,.3):
    H=np.array([[de/2,k],[k,-de/2]],complex); p=max(abs(expm(H,t)[1,0])**2 for t in np.linspace(0,2*np.pi/np.sqrt(k*k+de*de/4),4001))
    print(f"  delta={de}: p_max evolved {p:.6f} formula {k*k/(k*k+de*de/4):.6f}  bound {2*k*np.sqrt(max(1/p-1,0)):.4f}")
print("== Work cycle, energies e_i(phi)=E+a_i phi, conversion battery cost fixed at its phi0 value")
E,aa,ab,p0,p1=1.,1.,1.3,0.,.2
e=lambda s,p:E+s*p
cost=e(ab,p0)-e(aa,p0)
batt=[0]; b=0; b-=cost; b-=e(ab,p1)-e(ab,p0); b+=cost; b-=e(aa,p0)-e(aa,p1)
print("  yield",round(b,12)," (a_a-a_b)(p1-p0) =",round((aa-ab)*(p1-p0),12), "; reverse cycle gives the opposite sign")
b=0; b-=e(ab,p0)-e(aa,p0); b-=e(ab,p1)-e(ab,p0); b-=e(aa,p1)-e(ab,p1); b-=e(aa,p0)-e(aa,p1); print("  honest Hamiltonian cost at each phi: yield",round(b,12))
print("== R568 devices, clock part: states AB in {00,01,10,11}, clock qubit")
phi=.9; ph=np.diag([1,np.exp(1j*phi)]); nA=[0,0,1,1]; nB=[0,1,0,1]
UI=sum(np.kron(P(i,4),ph if (nA[i] or nB[i]) else I) for i in range(4)); UII=sum(np.kron(P(i,4),ph if nA[i] else I) for i in range(4))
lin=sum(np.kron(P(i,4),np.linalg.matrix_power(ph,nA[i]+nB[i])) for i in range(4))
sw=np.eye(4)[[0,2,1,3]]; H0=np.kron(np.diag([nA[i]+nB[i] for i in range(4)]),I)+np.kron(np.eye(4),np.diag([0,1]))
for nm,U in (("I",UI),("II",UII),("linear",lin)):
    # additive test: theta(11)-theta(10)-theta(01)+theta(00) from clock phase
    th=[np.angle(U[2*i+1,2*i+1]/U[2*i,2*i]) for i in range(4)]
    print(f"  Device {nm:6s} [bare H,U]={c(H0,U):.1e} [convert,U]={c(np.kron(sw,I),U):.4f} non-additivity {th[3]-th[1]-th[2]+th[0]:+.3f}")
print("  2 sin(phi/2)=",round(2*np.sin(phi/2),4),"; gate at phi=2pi commutes although generator does not:",end=" ")
ph=np.diag([1,np.exp(2j*np.pi)]); U=sum(np.kron(P(i,4),ph if nA[i] else I) for i in range(4)); print(round(c(np.kron(sw,I),U),12))
print("== C5 virial: H=p^2/2+x^4/4 and p^2/2+x^2/2; <2T> against <x V'> and <T>/E, finite difference grid")
x=np.linspace(-9,9,1201); dx=x[1]-x[0]; L=(np.diag(np.full(1201,2.))-np.diag(np.ones(1200),1)-np.diag(np.ones(1200),-1))/(2*dx*dx)
for nm,Vv,xV in (("x^2/2",x**2/2,x**2),("x^4/4",x**4/4,x**4)):
    w,v=np.linalg.eigh(L+np.diag(Vv)); 
    for j in (0,3): f=v[:,j]; T=f@L@f; print(f"  {nm} n={j}: stress 2T-xV' = {2*T-(f*f)@xV:+.1e}   T/E={T/w[j]:.4f}")
