"""Second set of referee tests (after reading PROOF.md). hbar = 1.
A. Corollary 3.3 (V_A V_B) on an entangled, chirped input, same local channel as attack.py.
B. Own optimiser on product inputs and on entangled inputs, general separable Kraus sets
   (not only message circuits), centred variances as PROOF.md defines them.
C. Proposition 4: position kernel of measure-and-push integrated by hand vs K r^2/2 plus noise.
"""
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(11)
print("A. entangled input exp(i c r^2/2), centre spread 30, push slope 1")
for w in (.5,.9,.97):
    s=.5*((1/w)/(1-w))**.25 *2**.5; c=w; Lc=30.                     # chirp chosen to track the push
    x=np.linspace(-9*s,9*s,4001); dx=x[1]-x[0]
    f=np.exp(-x**2/4/s**2+.5j*c*x**2); f/=np.sqrt((abs(f)**2).sum()*dx)
    df=np.gradient(f,dx,edge_order=2); pr=-1j*df
    P2=(abs(pr)**2).sum()*dx; tail=1/(16*Lc**2)                      # <P_A^2> = <p_r^2> + <T^2>/4
    read=(abs(x*f-pr)**2).sum()*dx+tail                              # read positions, output F=r
    VA=(1-w)*read+w*(1/w-1)**2*(P2+tail)                             # V_B equal by symmetry
    print(f"   w={w}: V_A=V_B={VA:.4f}, product={VA**2:.5f}, claimed floor={(1-w)**2:.5f}, ratio floor/product={(1-w)**2/VA**2:.2f}")

d=2
def gen(x,n,ent):
    # n product Kraus operators from A-instruments steered by a coin, B steered by A's result, then A again
    i=0
    def iso(k):
        nonlocal i
        M=(x[i:i+k*d*d]+1j*x[i+k*d*d:i+2*k*d*d]).reshape(k*d,d); i+=2*k*d*d
        return np.linalg.qr(M)[0].reshape(k,d,d)
    KS=[]; D=[]
    for c in range(2):
        A=iso(2)
        for a in range(2):
            B=iso(2)
            for b in range(2):
                u=iso(1)[0]; KS.append(np.kron(u@A[a],B[b])*(.5**.5)); D.append(x[i]); i+=1
    h=[]
    for _ in range(2):
        h.append(np.diag([x[i],x[i+1]])); i+=2
    if ent: v=x[i:i+4]+1j*x[i+4:i+8]; i+=8
    else: v=np.kron(x[i:i+2]+1j*x[i+2:i+4],x[i+4:i+6]+1j*x[i+6:i+8]); i+=8
    return KS,D,h[0],h[1],v/np.linalg.norm(v)
def rat(x,ent):
    KS,D,PA,PB,v=gen(x,0,ent); pa=np.kron(PA,np.eye(2)); pb=np.kron(np.eye(2),PB); T=pa+pb
    g=0;m=0;VA=VT=0
    for K,p in zip(KS,D):
        a=pa@K-K@pa; t=T@K-K@T+p*K; g=g+K.conj().T@a; m=m+K.conj().T@t
        VA+=np.linalg.norm(a@v)**2; VT+=np.linalg.norm(t@v)**2
    ev=lambda M:np.vdot(v,M@v)
    VA-=ev(g).real**2; VT-=ev(m).real**2
    al=(1j*ev(pa@(g-m)-(g-m)@pa)).real; be=(1j*ev(pb@g-g@pb)).real
    return .25*(abs(al)+abs(be))**2/(VA*VT+1e-10)
N=2*(16+2*(16+2*(8+1)))+4+8
print("B. largest (claimed right side)/(left side) found by optimiser, 12 starts each")
for ent in (0,1):
    b=[]
    for _ in range(12):
        r=minimize(lambda x:-rat(x,ent),rng.normal(size=N),method="L-BFGS-B",options=dict(maxiter=150,maxfun=80*N)); b.append(-r.fun)
    print("   ","entangled" if ent else "product  ",f"{max(b):.4g}")

print("C. measure-and-push: log kernel, numerical integral vs K r^2/2 potential + noise")
K,k,dt=1.3,.4,.02; q=np.linspace(-120,120,60001); dq=q[1]-q[0]
G=lambda y:(4*k*dt/(2*np.pi))**.25*np.exp(-k*dt*y**2)               # |G|^2 has variance 1/(4 k dt)
for X,Y in (((.7,-.3),(.1,.5)),((1.1,.2),(-.4,.9))):
    r,rp=X[0]-X[1],Y[0]-Y[1]; I=1
    for j,sg in ((0,1),(1,-1)):
        I=I*np.sum(G(q-X[j])*G(q-Y[j])*np.exp(1j*sg*K*dt*q*(r-rp)))*dq   # total push K(y_A-y_B) r
    pred=.5j*K*(r*r-rp*rp)-.5*k*((X[0]-Y[0])**2+(X[1]-Y[1])**2)-(K**2/4/k)*(r-rp)**2
    print("   ",np.log(I)/dt," predicted ",pred)
