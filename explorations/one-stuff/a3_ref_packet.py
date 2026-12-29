"""Uniform pull on lattice matter: exact one-particle check (Claude Code agent, referee).
H = (1/2){1+E x, h(k)}: uniform energy-type field. Exact identity i[H,P] = -(E/2){P'(k),h}.
The usual (continuum) momentum rule needs -E<h> instead. Also: 1/r tails."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
L=360; x=np.arange(L)-120
def hop(c):                      # c: {r: matrix}, kernel sum_r c_r |x+r><x|
    n=next(iter(c.values())).shape[0]; M=np.zeros((L*n,L*n),complex)
    for r,m in c.items(): M+=np.kron(np.diag(np.ones(L-abs(r)),-r),m)
    return M
I1=np.eye(1)
def run(h,P,E,k0,label,sig=8,times=(0.02,1.0,3.0),period=None,spinor=np.array([1.])):
    n=len(spinor); X=np.kron(np.diag(x),np.eye(n))
    H=h+E*(X@h+h@X)/2; w,V=np.linalg.eigh(H)
    psi=np.kron(np.exp(-(x-10.)**2/(4*sig**2)+1j*k0*x),spinor); psi=psi/np.linalg.norm(psi)
    c=V.conj().T@psi
    ho=V.conj().T@h@V; dw=w[:,None]-w[None,:]
    P0=(psi.conj()@P@psi).real
    for t in times:
        T=t*period; ph=np.exp(-1j*w*T); s=V@(ph*c)
        # integral of <h> dt, done exactly in the eigenbasis
        with np.errstate(all='ignore'):
            K=np.where(abs(dw)<1e-12,T,(np.exp(1j*dw*T)-1)/(1j*dw))
        loss=E*(c.conj()@(ho*K)@c).real
        gain=-((s.conj()@P@s).real-P0)
        edge=(abs(s[:20*n])**2).sum()+(abs(s[-20*n:])**2).sum()
        print(f"{label:22s} t/T={t:5.2f} field gives {loss:9.5f}  matter gains {gain:9.5f} ratio {gain/loss:8.5f}  overlap with start {abs(psi.conj()@s):.6f} edge {edge:.0e}")
a,b=1.5,0.5; E=0.02
h=hop({0:a*I1,1:-b/2*I1,-1:-b/2*I1})
def sinm(m):
    M=hop({m:0.5j*I1,-m:-0.5j*I1}); 
    v=np.exp(1j*0.3*x); val=(M@v)[L//2]/v[L//2]
    return M if val.real*np.sin(.3*m)>0 else -M
S1,S2=sinm(1),sinm(2); T=2*np.pi/(E*np.sqrt(a*a-b*b))
print("One band, h=1.5-0.5cos k, P=sin k. T = Bloch period")
for k0 in (0.0,0.8,-0.8): run(h,S1,E,k0,f"P=sin k, k0={k0}",period=T)
print("Small k, broad packet, short time: miss vs k^2/2 (reach 1) and k^4/6 (reach 2)")
E2=0.002
for k0 in (0.15,0.3,0.6):
    X=np.diag(x); psi=np.exp(-(x-60.)**2/(4*25.**2)+1j*k0*x); psi/=np.linalg.norm(psi)
    H=h+E2*(X@h+h@X)/2
    for P,nm in ((S1,"reach 1"),((8*S1-S2)/6,"reach 2")):
        rate=-(1j*(psi.conj()@(H@(P@psi)-P@(H@psi)))).real; print(f"  k0={k0} {nm}: matter/field-1 = {rate/(E2*(psi.conj()@h@psi).real)-1:+.5f}   cos k-1={np.cos(k0)-1:+.5f}")
print("Two bands, strong pull (tunnelling between bands): h=2+[[m,t(k)],[t*,-m]]")
m=0.15; h2=hop({0:np.array([[2+m,-0.5],[-0.5,2-m]]),1:np.array([[0,-0.35],[0,0]]),-1:np.array([[0,0],[-0.35,0]])})
P2=np.kron(S1,np.eye(2)); run(h2,P2,0.02,0.2,"two bands",times=(0.5,1,2,4),period=2*np.pi/(0.02*2),spinor=np.array([1,.6])/np.hypot(1,.6))
print("1/r tails, P=k: kernel of P'(k)-1 (should vanish if tails rescue closure)")
r=np.arange(1,6); N=2000; k=(np.arange(N)-N//2+.5)*2*np.pi/N; Pk=np.array([(k*np.exp(1j*k*q)).mean() for q in r]); print("  r*P(r)/(-i), size at r=1..5 :",np.round((r*Pk/(-1j)).real,3)," no fall-off")
