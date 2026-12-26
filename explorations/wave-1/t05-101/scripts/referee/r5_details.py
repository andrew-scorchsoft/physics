"""Line-by-line checks of statements in PROOF.md / README.md, with the referee's own generator."""
import numpy as np
from r1_attack_lib import gen
rng=np.random.default_rng(3)
def cg(d):return rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
tl=lambda L:L-np.trace(L)/len(L)*np.eye(len(L))
print("1. tr(D_L D_K) formula and vanishing cross term")
m=0;c=0
for t in range(300):
    d=rng.integers(2,6);L=tl(cg(d));K=tl(cg(d));L/=np.linalg.norm(L);K/=np.linalg.norm(K);H=cg(d);H=H+H.conj().T
    Z=np.zeros((d,d));DL=gen(Z,[L]);DK=gen(Z,[K])
    f=abs(np.trace(L@K))**2+d/2*np.trace(L.conj().T@L@K.conj().T@K).real+.5
    m=max(m,abs(np.trace(DL@DK)-f));c=max(c,abs(np.trace(gen(H,[])@DL)))
print(f"   worst errors {m:.1e}, {c:.1e}")
print("2. 'evenly spread state gets 99.94% of S^2/(2(d+1)) for d=8' (weak watching)")
for d in (2,3,8,16):
    E=np.sort(rng.normal(size=d));G=1e-3*np.diff(E).min();ev=np.linalg.eigvals(gen(np.diag(E),[np.sqrt(G)*np.ones((d,d))/d]))
    w=np.subtract.outer(E,E).ravel();S=-ev.real.sum();print(f"   d={d}: {((w**2).sum()-(ev.imag**2).sum())/(S*S/2/(d+1)):.5f}")
print("3. PROOF E4 / README 'timed looks: least scrambling about e*w'. Fixed axis, w=1, look strength x")
for u in (.03,.003):
    th=np.pi+u;R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]]);e=u/th
    x0=np.arccosh(1/np.cos(u))
    for x in (x0*1.0000001,2*x0,10*x0,3.,30.):
        l=np.linalg.eigvals(np.diag([1,np.exp(-2*x)])@R);l=l[np.argmax(abs(l))]
        r=-np.log(abs(l))/th;v=abs(np.angle(l))/th
        print(f"   u={u} x/x0={x/x0:9.2f}: slowdown {1-v:.6f} (e={e:.6f}), rate/(e w)={r/e:.5f}, rate/(pi/2 e^2 w)={r/(np.pi/2*e*e):.4f}")
w=2*np.pi*429.228e12
for n,e in (("1 mm",1.09e-19),("Skytree",21.18/429.228e12),("Earth",6.96e-10)):print(f"   {n}: strong timed looks scramble in {1/(np.pi/2*e*e*w):.2g} s (README says {1/(e*w):.2g} s)")
print("4. Stops with p<1/2: rates K p (go->stop), K(1-p) (stop->go). Hermitian jumps cannot do this with one stop and one go.")
p=.1;K=200.
Pi=np.diag([1,0.]);H=np.kron(np.diag([.5,-.5]),Pi)
up=np.sqrt(K*p)*np.kron(np.eye(2),[[0,0],[1,0]]);dn=np.sqrt(K*(1-p))*np.kron(np.eye(2),[[0,1],[0,0]])
ev=np.linalg.eigvals(gen(H,[up,dn]));z=ev[(ev.imag>.5)];z=z[np.argmax(z.real)];print(f"   unequal rates: W={z.imag:.6f} rate={-z.real:.2e} predicted {1-p}, {p*(1-p)/K:.2e}")
for N in (1,4,9):
    n=N+1;Pi=np.diag([1.]*N+[0]);H=np.kron(np.diag([.5,-.5]),Pi)
    ls=[]                                  # repair: N 'go' settings + 1 stop, Hermitian hopping between all of them
    for i in range(n):
        for j in range(i):
            X=np.zeros((n,n));X[i,j]=X[j,i]=1;ls.append(np.sqrt(K/n)*np.kron(np.eye(2),X))
    ev=np.linalg.eigvals(gen(H,ls));z=ev[ev.imag>.3];z=z[np.argmax(z.real)]
    p=1/n;print(f"   repair, {N} go + 1 stop, Hermitian: W={z.imag:.6f} (1-p={1-p:.6f}), rate={-z.real:.2e}, p(1-p)w^2/K={p*(1-p)/K:.2e}")
print("5. E1 with degenerate levels: jumps commute with H but not with each other")
H=np.diag([0,0,1.,1.]);A=np.zeros((4,4),complex);B=A.copy();h=cg(2);A[:2,:2]=h+h.conj().T;h=cg(2);A[2:,2:]=h+h.conj().T
h=cg(2);B[:2,:2]=h+h.conj().T;h=cg(2);B[2:,2:]=h+h.conj().T
M=gen(H,[A,B]);e02=np.zeros(16);e02[2]=1;v=M@e02;print(f"   |1><3| is a mode? residual {np.linalg.norm(v-v[2]*e02):.2f}; frequencies still 0,+-1: {np.allclose(np.sort(np.linalg.eigvals(M).imag),[-1]*4+[0]*8+[1]*4)}")
print("6. Non-Hermitian traceless jump diag(1,z,z^2), z=exp(2 pi i/3), levels 0,1,2: linear price for two ticks of three")
z=np.exp(2j*np.pi/3);
for sgn in (1,-1):
  L=np.diag([1,z**sgn,z**(2*sgn)]);k=.01;ev=np.linalg.eigvals(gen(np.diag([0,1.,2.]),[np.sqrt(k)*L]));q=ev[ev.imag>.5];print("   (rate,freq)",[(round(-a.real,5),round(a.imag,5)) for a in q])
