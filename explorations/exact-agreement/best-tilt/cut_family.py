"""Test 1 (exact diagonalisation). The one-sided cut family on free-fermion chains.
U(T) = E_{M-1}(T_M-T_{M-1}) ... E_1(T_2-T_1) exp(-iHT_1),  E_j(s) = exp(-i s H restricted to the right of cut j).
Advance of block j: h_j = P E_j K_j E_j^+ P^+, K_j = H_{>j-1} - H_{>j}, P = product of the later E's.
We measure tail(n) = || rows of h_j lying at least n sites beyond cut j ||  (single-particle matrices)."""
import numpy as np, sys
from scipy.linalg import eigh
def ham(N,a=0.0,phi=np.pi/2):
    H=np.zeros((N,N),complex)
    i=np.arange(N-1); H[i,i+1]=1
    i=np.arange(N-2); H[i,i+2]=a*np.exp(1j*phi)
    return H+H.conj().T
class Cut:
    def __init__(s,H,L):
        s.H=H;s.L=L;s.N=len(H);s.M=s.N//L;s.eig={}
    def E(s,j,t):                     # j = number of blocks to the left of the cut
        if j not in s.eig: s.eig[j]=eigh(s.H[j*s.L:,j*s.L:])
        w,v=s.eig[j]; return (v*np.exp(-1j*w*t))@v.conj().T
    def advance(s,j,S):               # j = 1..M; S[j] = T_{j+1}-T_j
        L=s.L; K=np.zeros_like(s.H); a=(j-1)*L
        K[a:,a:]=s.H[a:,a:]; K[a+L:,a+L:]-=s.H[a+L:,a+L:]
        X=K
        for i in range(j,s.M):
            c=i*L
            if S[i]==0: continue
            E=s.E(i,S[i])
            X[c:,:]=E@X[c:,:]; X[:,c:]=X[:,c:]@E.conj().T
            # nothing beyond the next cut: later factors act trivially
            if c+L<s.N and np.abs(X[c+L:,:]).max()<1e-17: break
        return X
    def U(s,T):
        w,v=eigh(s.H); U=(v*np.exp(-1j*w*T[1]))@v.conj().T
        for j in range(1,s.M):
            c=j*s.L; U[c:,:]=s.E(j,T[j+1]-T[j])@U[c:,:]
        return U
def tails(X,c): return np.array([np.linalg.norm(X[z:,:],2) for z in range(c,len(X),4)])
def rate(t,lo=1e-12,hi=1e-2,step=4):
    k=np.where((t<hi)&(t>lo))[0]
    if len(k)<4: return np.nan
    x=k*step; return -np.polyfit(x,np.log(t[k]),1)[0]
if __name__=="__main__":
    N=384
    H=ham(N)
    part=sys.argv[1]
    if part=="A":
     print("A. nearest-neighbour chain, v = 2. Uniform ramp T_{j+1}-T_j = delta*L.")
     print("   predicted rate = arccosh(1/x) - sqrt(1-x^2), x = v*delta  (decay of the signal along the tilt line)")
     for L in (8,16,32):
         F=Cut(H,L); 
         for x in (0.5,0.7,0.8,0.9,1.0,1.1,1.3):
             d=x/2; S=np.full(F.M+1,d*L); X=F.advance(1,S); t=tails(X,L)
             at=lambda n:t[n//4]
             p=np.arccosh(1/x)-np.sqrt(1-x*x) if x<1 else 0
             print(f"   L={L:2d} v*tilt={x:.1f}  tail at 64,128,192,256 sites: "+" ".join(f"{at(n):.1e}" for n in (64,128,192,256))+f"   rate {rate(t):.3f}  predicted {p:.3f}")
    if part=="B":
     print("B. worst of 20 random or alternating tilts within the limit, L=16")
     rng=np.random.default_rng(1); F=Cut(H,16)
     for x in (0.7,0.8,0.9):
         W=0
         for r in range(20):
             S=(rng.choice([-1,1],F.M+1) if r%2 else rng.uniform(-1,1,F.M+1))*x/2*16
             if r==0: S=np.array([(-1)**j for j in range(F.M+1)])*x/2*16.
             W=np.maximum(W,tails(F.advance(1,S),16))
         t=tails(F.advance(1,np.full(F.M+1,x/2*16)),16)
         print(f"   v*tilt={x}: worst tail at 64,128: {W[16]:.1e} {W[32]:.1e}   ramp: {t[16]:.1e} {t[32]:.1e}")
    if part=="C":
     print("C. unequal speeds: E = 2cos k - 0.6 sin 2k, speeds 3.2 one way and 1.617 the other. L=16")
     k=np.linspace(-np.pi,np.pi,200001); v=-2*np.sin(k)-1.2*np.cos(2*k); print("   max, min group velocity",v.max().round(3),v.min().round(3))
     F=Cut(ham(N,0.3),16)
     for x in (0.2,0.25,0.29,0.35,0.45,0.55,0.62,0.75):
         o=[]
         for sg in (1,-1):
             t=tails(F.advance(1,np.full(F.M+1,sg*x*16)),16); o.append(f"{t[32]:.1e} {t[64]:.1e}")
         print(f"   |tilt|={x:.2f}: tail at 128,256 sites, rising clock {o[0]}   falling clock {o[1]}   (1/3.2=0.3125, 1/1.617=0.618)")
