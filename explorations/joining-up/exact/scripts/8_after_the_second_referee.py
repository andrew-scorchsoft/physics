"""Checks made after the second referee's report, with our own code.
A. Section 9's pair model built as a channel in Fock space, PHASES INCLUDED, with both signs.
B. The Bell-state counterexample to 'no shared loss of coherence is enough' (section 12).
C. Can the field that watches the total break (i) with species 1 starting in its vacuum?
D. The leaky law's limit of N/T, from the closed form.
E. How far short a cell's response falls near the edge of a run, in section 7's example without a leak."""
import numpy as np, itertools
from math import pi
from scipy.linalg import expm
print("A. M = 2: 2 modes h, 2 modes g, species 2 has O and 4 excited states. Cut-off 7 quanta per mode, burst size n = 0.15")
M,cut,q,n=2,7,.1,.15; p=M*q; lam=np.sqrt(n/(n+1)); dim=cut**(2*M)
a=np.diag(np.sqrt(np.arange(1,cut)),1); I=np.eye(cut)
def mode(op,j): 
    X=np.eye(1)
    for l in range(2*M): X=np.kron(X,op if l==j else I)
    return X
A=[mode(a,j) for j in range(2*M)]; cells=list(itertools.product(range(M),range(M)))      # mode i = h_i, mode M+j = g_j
vac=np.zeros(dim); vac[0]=1
def burst(i,j,ph):                 # squeezed state with <a_g a_h> = ph sqrt(n(n+1))
    s=np.zeros(dim,complex); v=vac.astype(complex); up=A[i].T@A[M+j].T
    for k in range(cut): s+=(ph*lam)**k*v/np.sqrt(n+1); v=up@v/(k+1)
    return s
for sign,name in ((-1,"as we printed it, <aa> ~ e^{-iu}"),(+1,"repaired,          <aa> ~ e^{+iu}")):
    kr=[]
    for c,(i,j) in enumerate(cells):
        for u in (0,2*pi/3,4*pi/3):
            v=np.zeros(1+M*M,complex); v[0]=np.sqrt(q); v[1+c]=np.exp(1j*u)*np.sqrt(p); kr.append((v/np.sqrt(3),burst(i,j,np.exp(sign*1j*u))))
    eff=sum(np.outer(v,v.conj()) for v,_ in kr); rest=np.eye(1+M*M)-eff
    # L(|x><y|) = sum <v|x><y|v> |s><s| + <y|rest|x> |vac><vac|. Expectation of X:
    ex=lambda X,x,y: sum(v[x].conj()*v[y]*(s.conj()@(X@s)) for v,s in kr)+rest[y,x]*(vac@(X@vac))
    r=[abs(ex(A[M+j]@A[i],1+c,0)) for c,(i,j) in enumerate(cells)]
    nv=[ex(A[k].T@A[k],0,0).real for k in range(2*M)]; own=[ex(A[i].T@A[i],1+c,1+c).real for c,(i,j) in enumerate(cells)]
    oth=ex(A[1].T@A[1],1,1).real; off=max(abs(ex(A[M+j].T@A[M+l],1+cells.index((i,l)),1+c)) for c,(i,j) in enumerate(cells) for l in range(M) if l!=j)
    print(f"   {name}: least eigenvalue of 'do nothing' {np.linalg.eigvalsh(rest)[0]:.2f}; responses {np.round(r,4)}; vacuum glow per mode {np.round(nv,4)}")
    print(f"      own mode with psi_ij there {np.round(own,4)} (no extra heat); a mode the cell doesn't touch {oth:.4f} (its glow is switched off); between cells {off:.1e}")
print(f"   formula: r = {np.sqrt(p*q*n*(n+1)):.4f}, glow = {M*q*n:.4f}")
print("\nB. Two qubits start in |00>. The field jumps 0->1 with (a1+ + a2+), 0->2 with (a1+ - a2+), equal rates. Then species 1 turns if z = 2.")
s=np.array([[0,0],[1.,0]]); i2=np.eye(2); a1=np.kron(s,i2); a2=np.kron(i2,s); Lp,Lm=(a1+a2),(a1-a2)
basis=[np.eye(4)[:,[k]]@np.eye(4)[[l]] for k in range(4) for l in range(4)]
D=lambda ops: np.array([sum(L@b@L.T-.5*(L.T@L@b+b@L.T@L) for L in ops).ravel() for b in basis]).T
print("   summed over the field: |shared version - separate version| =",abs(D([Lp,Lm])-D([np.sqrt(2)*a1,np.sqrt(2)*a2])).max(),"(so no shared loss of coherence in total)")
r0=np.zeros((4,4));r0[0,0]=1; rho={0:r0,1:0*r0,2:0*r0}; dt=1e-3; K=Lp.T@Lp+Lm.T@Lm
for _ in range(8000):
    d0=-.5*(K@rho[0]+rho[0]@K); rho[1]=rho[1]+dt*Lp@rho[0]@Lp.T; rho[2]=rho[2]+dt*Lm@rho[0]@Lm.T; rho[0]=rho[0]+dt*d0
def pt(r): return np.linalg.eigvalsh(r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4))[0]
U=np.kron(np.diag([1,-1.]),i2); print("   field forgotten, before the turn: %.4f;  after it: %.4f  (least partial-transpose eigenvalue; -0.5 is a Bell state). Trace %.4f"%(pt(sum(rho.values())),pt(rho[0]+rho[1]+U@rho[2]@U),np.trace(sum(rho.values()))))
print("\nC. Map from species 2 to species 1, species 1 starting in its vacuum, the field at rest. Test Y + (i/2)(J + X J X^T) >= 0.")
J=np.array([[0,1.],[-1,0]])
def XY(shared,lam,sig,Om,w,t):
    B=np.zeros((6,6));B[0,1]=B[2,3]=B[4,5]=1;B[1,0]=B[3,2]=-w*w;B[1,4]=B[3,4]=-lam;B[5,4]=-Om**2;B[5,0]=B[5,2]=-lam
    G=lam**2/(4*sig)*np.ones((2,2)) if shared else lam**2/(2*sig)*np.eye(2);N=np.zeros((6,6));N[np.ix_([1,3],[1,3])]=G;N[5,5]=sig
    X=expm(np.block([[-B,N],[np.zeros((6,6)),B.T]])*t);F=X[6:,6:].T;Q=F@X[:6,6:];return F[:2,2:4],F[:2,:2]@np.diag([1/(2*w),w/2])@F[:2,:2].T+Q[:2,:2]
rng=np.random.default_rng(4); P=np.exp(rng.uniform(-1.5,1.5,(20000,5)))
for sh in (True,False):
    v=[]; cpmin=9
    for x in P:
        X,Y=XY(sh,*x)
        if abs(X).max()>50: continue
        v.append(np.linalg.eigvalsh(Y+.5j*(J+X@J@X.T))[0]); cpmin=min(cpmin,np.linalg.eigvalsh(Y+.5j*(J-X@J@X.T))[0])
    v=np.array(v); print(f"   {'watches the sum     ' if sh else 'each kind on its own'}: worst {v.min():+.4f}, fails at {np.mean(v<-1e-6)*100:.1f}% of {len(v)} random settings; legal check {cpmin:+.1e}")
print("\nD. leaky bosons, kap = 0.5, c = 0.3: closed-form limit of N/T =",end=" ")
sg=(np.arange(4000)+.5)*30/4000; rho_=sg*np.exp(-sg)*30/4000; de=1-sg; lx=np.linspace(np.log(1e-4),np.log(1e4),4001); x=np.exp(lx)
y=np.array([np.sum(rho_*abs(1-np.exp((1j*de-.5)/(2*z)))**2/(de**2+.25)) for z in x]); print(f"{.09/pi*np.trapezoid(y*x,lx):.5f}")
print("\nE. response at rest, no leak, T = 200, cell this far from the end: ",end="")
src=open('7_after_the_referee.py').read(); exec(src[src.index('def cell('):src.index('print("B. cell')].replace("c*np.trapezoid","0.3*np.trapezoid"))
print({b:round(float(cell(1.0001,200,b,0.)),4) for b in (0,5,10,20,40,100)})
