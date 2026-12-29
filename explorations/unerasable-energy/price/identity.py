"""Best outside record of the energy = half the root of the inside's time Fisher information.
Three independent routes on random states and on a local spin chain, plus the delay test.  numpy only."""
import numpy as np
rng=np.random.default_rng(7)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
def herm(d): a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return (a+a.conj().T)/2
def state(d): v=rng.normal(size=d)+1j*rng.normal(size=d); return v/np.linalg.norm(v)
def std(K,p): k=K@p; m=(p.conj()@k).real; return np.sqrt(max(0,(k.conj()@k).real-m*m))
def best_record(H,psi,da,db):
    """least squares over Hermitian M on B, |(H-M)psi| minimal: solves  M s + s M = R + R^dag  (s=rho_B)."""
    Psi=psi.reshape(da,db); Phi=(H@psi).reshape(da,db)
    s=Psi.T@Psi.conj(); R=Phi.T@Psi.conj()          # B x B
    w,V=np.linalg.eigh(s); C=V.conj().T@(R+R.conj().T)@V
    den=w[:,None]+w[None,:]; M=np.where(den>1e-11,C/np.where(den>1e-11,den,1),0)
    M=V@M@V.conj().T; return (M+M.conj().T)/2
def qfi(rho,drho):
    w,V=np.linalg.eigh(rho); D=V.conj().T@drho@V; den=w[:,None]+w[None,:]
    return float(np.sum(np.where(den>1e-11,2*abs(D)**2/np.where(den>1e-11,den,1),0)))
def red(psi,da,db): P=psi.reshape(da,db); return P@P.conj().T
def dred(H,psi,da,db):
    P=psi.reshape(da,db); D=(-1j*H@psi).reshape(da,db); return D@P.conj().T+P@D.conj().T
def sqrtm(r): w,V=np.linalg.eigh(r); return (V*np.sqrt(np.clip(w,0,None)))@V.conj().T
def fid(a,b): s=sqrtm(a); return np.sum(np.sqrt(np.clip(np.linalg.eigvalsh(s@b@s),0,None)))
def bures(H,psi,da,db,t=1e-3):
    w,V=np.linalg.eigh(H); ev=lambda t:V@(np.exp(-1j*w*t)*(V.conj().T@psi))
    return 8*(1-fid(red(ev(-t/2),da,db),red(ev(t/2),da,db)))/t**2
print("A. identity on random global states, H random on the whole system (da<=db)")
bad=0;mx=0
for da,db in [(2,2),(2,4),(3,5),(4,4),(4,8)]:
    for _ in range(40):
        H=herm(da*db);psi=state(da*db);M=best_record(H,psi,da,db)
        e=std(H-np.kron(np.eye(da),M),psi);f=np.sqrt(qfi(red(psi,da,db),dred(H,psi,da,db)))/2
        mx=max(mx,abs(e-f))
        # speed limit with random O and random (non optimal) M
        O=np.kron(herm(da),np.eye(db));M2=np.kron(np.eye(da),M+0.3*herm(db))
        r=abs(2*((H@psi).conj()@(O@psi)).imag)
        bad+= r>2*std(H-M2,psi)*std(O,psi)+1e-10
    print(f"  dims {da}x{db}: least squares {e:.8f}  Fisher/2 {f:.8f}  Bures step {np.sqrt(bures(H,psi,da,db))/2:.6f}")
print(f"  largest |difference| over 200 cases {mx:.1e}; speed limit violations {bad}/200")
print("B. local chain, 9 spins, mixed-field Ising. Region A = 3 left spins; record on the right n-3-g spins, read after delay T")
n=9
def op(o,i):
    r=np.eye(1)
    for j in range(n): r=np.kron(r,o if j==i else I)
    return r
H=sum(op(Z,i)@op(Z,i+1) for i in range(n-1))+sum(1.05*op(X,i)+0.5*op(Z,i) for i in range(n)); H=H.real
w,V=np.linalg.eigh(H)
psi0=np.array([1.]);
for i in range(n): th=rng.uniform(0,np.pi);psi0=np.kron(psi0,[np.cos(th/2),np.sin(th/2)])
psi=V@(np.exp(-1j*w*0.7)*(V.T@psi0))
rate=0;O=None
da=8
F=qfi(red(psi,da,2**(n-3)),dred(H,psi,da,2**(n-3)))
print(f"   Fisher floor for a clock in A at t=0: {np.sqrt(F)/2:.4f};  sd of H itself {std(H,psi):.4f}")
# SLD of rho_A is the optimal inside observable
rho=red(psi,da,2**(n-3));dr=dred(H,psi,da,2**(n-3));ww,VV=np.linalg.eigh(rho);D=VV.conj().T@dr@VV
L=VV@(2*D/(ww[:,None]+ww[None,:]))@VV.conj().T;L/=np.linalg.norm(L,2);LO=np.kron(L,np.eye(2**(n-3)))
rt=abs(2*((H@psi).conj()@(LO@psi)).imag);sd=std(LO,psi)
for g in (0,2,4):
    for T in (0,0.25,0.5,1,2,4,8):
        U=(V*np.exp(-1j*w*T))@V.T; p=U@psi; dA=2**(3+g);dB=2**(n-3-g)
        M=np.kron(np.eye(dA),best_record(H,p,dA,dB)); e=std(H-M,p)
        MT=U.conj().T@M@U; c=abs(psi.conj()@((MT@LO-LO@MT)@psi))
        print(f"   gap {g} delay {T:4.2f}: best error {e:.4f}  floor {np.sqrt(F)/2:.4f}  rate {rt:.4f} <= 2e sd + |<[M(T),O]>| = {2*e*sd+c:.4f} ({'ok' if rt<=2*e*sd+c+1e-9 else 'FAIL'})  comm {c:.1e}")
