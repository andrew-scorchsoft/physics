"""Referee's own tests, written before the author's folder was opened. hbar = 1.

Part 1: random local channels in small dimension, for any Hermitian P_A, P_B
(the commutator form of the bound uses no property of momentum).
 V_X = sum_K ||(X K - K X) psi||^2 ;  alpha = i<[P_A, g-m]> ; beta = i<[P_B, g]>
 claim: V_A V_T >= (|alpha|+|beta|)^2 / 4
Tested on product, separable-mixed and entangled inputs, with a classical carrier.

Part 2: explicit continuous-variable channel, on a grid, that conserves mean total
momentum exactly, has a translation-independent push, uses only shared dice and local
measure-and-prepare, and breaks the bound on an entangled input.
"""
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(5)
def herm(d): a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return (a+a.conj().T)/2
def instr(d,n):
    a=rng.normal(size=(n*d,d))+1j*rng.normal(size=(n*d,d)); q,_=np.linalg.qr(a); return q.reshape(n,d,d)
def vec(d): v=rng.normal(size=d)+1j*rng.normal(size=d); return v/np.linalg.norm(v)
def ratio(blocks,PA,PB,sts):
    """blocks[z]=[(A,B,dpi)], sts=[(q,z,psi)]"""
    dA,dB=len(PA),len(PB); IA,IB=np.eye(dA),np.eye(dB)
    pa=np.kron(PA,IB); pb=np.kron(IA,PB); T=pa+pb
    VA=VT=al=be=al2=0
    for z,bl in enumerate(blocks):
        g=np.zeros_like(pa,dtype=complex); m=g.copy(); Ks=[]
        for A,B,dp in bl:
            K=np.kron(A,B); DA=pa@K-K@pa; DT=T@K-K@T+dp*K
            g+=K.conj().T@DA; m+=K.conj().T@DT; Ks.append((DA,DT))
        for q,zz,psi in sts:
            if zz!=z: continue
            ev=lambda M: (psi.conj()@M@psi)
            for DA,DT in Ks: VA+=q*np.linalg.norm(DA@psi)**2; VT+=q*np.linalg.norm(DT@psi)**2
            al+=q*(1j*ev(pa@(g-m)-(g-m)@pa)).real; be+=q*(1j*ev(pb@g-g@pb)).real
    return VA*VT, (abs(al)+abs(be))**2/4, (al+be)**2/4
def locc(dA,dB,n,scale=1.):
    out=[]
    for A in instr(dA,n):
        for B in instr(dB,n):
            u=expm(1j*scale*herm(dA)); v=expm(1j*scale*herm(dB))
            out.append((u@A,v@B,rng.normal()))
    return out
if __name__=="__main__":
    for kind in ("product","separable mixed","entangled"):
        worst=9e9; worstgen=9e9
        for _ in range(3000):
            dA,dB=rng.integers(2,4,2); PA,PB=herm(dA),herm(dB)
            nz=rng.integers(1,3); bl=[locc(dA,dB,2,rng.choice([.1,1.])) for _ in range(nz)]
            if kind=="product": sts=[(1.,0,np.kron(vec(dA),vec(dB)))]
            elif kind=="entangled": sts=[(1.,0,vec(dA*dB))]
            else:
                q=rng.dirichlet(np.ones(4)); sts=[(q[i],rng.integers(nz),np.kron(vec(dA),vec(dB))) for i in range(4)]
            l,r,r0=ratio(bl,PA,PB,sts)
            worst=min(worst,l/r); worstgen=min(worstgen,l/r0)
        print(f"{kind:16s} 3000 random local channels: smallest LHS/claimed RHS {worst:.4f}; LHS/general-channel RHS {worstgen:.4f}")
    # targeted qubit channel: m=0, T-eigenstate input
    Z=np.diag([1.,-1]).astype(complex); e=np.eye(2); w=.5
    # outputs need momentum t/w, so use a 4-level system with P=diag(1,-1,2,-2)
    P=np.diag([1.,-1,2,-2]).astype(complex); E=np.eye(4)
    ket=lambda o,b: np.outer(o,b.conj())
    ph=np.exp(1j*np.pi/4)
    bA=[np.array([1,s,0,0])/2**.5 for s in(1,-1)]; bB=[np.array([1,s*1j,0,0])/2**.5 for s in(1,-1)]
    bl=[]
    for i in range(2):
        for j in range(2):
            bl.append((w**.5*ket(E[i+2],E[i]),ket(E[j+2],E[j]),0.))             # p -> p/w
            s=0 if i==j else 1
            bl.append(((1-w)**.5*ket(E[s],bA[i]),ket(E[1-s],bB[j]),0.))         # read phase, push +-
    # the channel is defined on the two lowest levels of each body; leave the rest alone
    Q=np.diag([1,1,0,0]).astype(complex); R=np.eye(4)-Q
    bl+=[(Q,R,0.),(R,Q,0.),(R,R,0.)]
    S=sum(np.kron(A.conj().T@A,B.conj().T@B) for A,B,_ in bl); 
    TT=np.kron(P,np.eye(4))+np.kron(np.eye(4),P)
    M=sum(np.kron(A,B).conj().T@TT@np.kron(A,B) for A,B,_ in bl)-TT
    psi=np.zeros(16,complex); psi[1]=1/2**.5; psi[4]=1/2**.5
    print("4-level example: trace-preserving err %.1e, mean conservation err %.1e"%(abs(S-np.eye(16)).max(),abs(M).max()))
    print("   LHS %.3e  claimed RHS %.4f"%ratio([bl],P,P,[(1.,0,psi)])[:2])

    # Part 2: grid
    print("continuous example (hbar=1): with prob w read p_A,p_B and output p_A/w,p_B/w;")
    print("  else read x_A,x_B and output packets of momentum +-kappa*(x_A-x_B)")
    w=.5;kap=1.;s=1.
    for Lc in (1.,3.,10.):
        N=512; Lbox=16*max(Lc,s); x=(np.arange(N)-N/2)*Lbox/N; k=2*np.pi*np.fft.fftfreq(N,Lbox/N)
        XA,XB=np.meshgrid(x,x,indexing="ij"); KA,KB=np.meshgrid(k,k,indexing="ij")
        r=XA-XB; X=(XA+XB)/2
        ps=np.exp(-r**2/4/s**2-X**2/4/Lc**2).astype(complex); ps/=np.linalg.norm(ps)
        F=np.fft.fft2(ps,norm="ortho"); op=lambda D: np.fft.ifft2(D*F,norm="ortho")
        eps=1e-3 # momentum spread of each prepared packet
        def V(D,out,extra):
            Dp=op(D)
            a=np.sum(abs(ps)**2*(out**2+extra))-2*np.sum((out*ps.conj()*Dp).real)+np.sum(abs(Dp)**2)
            b=np.sum(abs(F)**2*((D/w-D)**2+extra)); return (1-w)*a+w*b
        VA=V(KA,kap*r,eps**2); VT=V(KA+KB,0*r,2*eps**2)
        print(f"  spread of centre {Lc:5.1f}: V_A={VA:.4f} V_T={VT:.6f} product={VA*VT:.6f}  claimed floor <dg>^2={(1-w)**2*kap**2:.4f}")
