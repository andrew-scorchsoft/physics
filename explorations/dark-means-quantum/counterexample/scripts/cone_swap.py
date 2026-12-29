"""Can a memory that only touches the field inside a past light cone take out a packet and leave the vacuum dark?
Lattice field with a strict light cone: phi(n+1,j)+phi(n-1,j)=c[phi(n,j+1)+phi(n,j-1)], phi(n,0)=0 (s-waves in 3+1).
Dispersion cos w = c cos k. Massless: c=1. Gap: w>=arccos(c). Signals move one site per step at most.
Swap = three shears  exp(i X_f m1) exp(i P_f m2) exp(i X_f m1), done at three depths, each wholly in the past of the next.
"""
import numpy as np
J=700
def setup(c):
    k=np.pi*np.arange(1,J+1)/(J+1); w=np.arccos(c*np.cos(k)); return k,w,np.sqrt(2/(J+1))/np.sqrt(2*np.sin(w))
def vec(P,n,js):
    k,w,N=P; return N[:,None]*np.sin(np.outer(k,js))*np.exp(1j*w*n)[:,None]
def ri(V): return np.vstack([V.real,V.imag])
def fit(P,target,T,R):
    """best real-linear approximation to target from slices n=-T,-T+1, sites 1..R"""
    A=np.hstack([vec(P,-T,np.arange(1,R+1)),vec(P,-T+1,np.arange(1,R+1))])
    x,*_=np.linalg.lstsq(ri(A),ri(target[:,None])[:,0],rcond=1e-11)
    return A@x,x
# packet: made by the field on slice -8, within 6 sites of the axis.
# The far shear must sit deep enough to hold the packet: waves move at speed <= c, so depth Tb needs Tb-2Ta > c Tb.
T0=8;r0=6
def packet(P):
    js=np.arange(1,r0+1); g=js*np.exp(-(js/2.5)**2); v=vec(P,-T0,js)@g; return v/np.linalg.norm(v)
print("Distance from i*f to the real span of the cone's data at depth T (1 = no help at all)")
Ts=[20,40,80,160,300]
print(" gap      "+"".join(f"T={t:<9d}" for t in Ts))
for c in (np.cos(1.0),np.cos(.5),np.cos(.25),1.0):
    P=setup(c); f=packet(P); f=f/np.linalg.norm(f)
    print(f" {np.arccos(c):.2f}  "+"".join(f"{np.linalg.norm(1j*f-fit(P,1j*f,T,T-T0-r0)[0]):<11.2e}" for T in Ts))
# full swap
def u(h): return np.concatenate([np.sqrt(2)*h.real,np.sqrt(2)*h.imag,[0,0]])
def mem(i): e=np.zeros(2*J+2); e[2*J+i]=1; return e
n=J+1
def Om(v):  # symplectic form acting on order (x_k, p_k, xm, pm)
    o=np.zeros_like(v); o[:J]=v[J:2*J]; o[J:2*J]=-v[:J]; o[2*J]=v[2*J+1]; o[2*J+1]=-v[2*J]; return o
def shear(S,a,b):  # S -> exp(gate) S ; gate generator (a.R)(b.R), a on field, b on memory
    return S+np.outer(Om(a),b@S)+np.outer(Om(b),a@S)
def swap(P,f,Ta,Tb):
    """near shear at T0 (exact), middle at depth Ta, far at depth Tb"""
    h1=f; h2=fit(P,1j*f,Ta,Ta-T0-r0)[0]; h3=fit(P,f,Tb,Tb-2*Ta)[0]
    # X_f = u(f)/sqrt2.R/..., use canonical pair X=(sqrt2 Re f).., so that [X,P]=i
    X1=u(h1)/np.sqrt(2);P2=u(h2)/np.sqrt(2);X3=u(h3)/np.sqrt(2)
    S=np.eye(2*n); S=shear(S,X3,mem(1)); S=shear(S,-P2,mem(0)); S=shear(S,X1,mem(1)); return S
def quanta(S): 
    V=.5*S@S.T; d=np.diag(V); N=(d-.5)/2*1.0
    return d.sum()/2-n/2, d[2*J:].sum()/2-.5
print("\nFull three-shear swap: quanta made from the vacuum (0 = exactly dark)")
for c,depths in ((np.cos(1.0),((20,120),(30,180),(40,240),(60,400),(90,600))),(1.0,((20,120),(40,240),(90,600)))):
    P=setup(c); f=packet(P)
    for Ta,Tb in depths:
        q=quanta(swap(P,f,Ta,Tb)); print(f"  gap {np.arccos(c):.2f}  depths {T0},{Ta},{Tb}: total {q[0]:.2e}, left in the memory (false clicks) {q[1]:.2e}")
# interventions
print("\nSomebody acts (M, a squeeze at one place) in the middle of the middle shear; someone else (N) reads the field")
P=setup(np.cos(1.0)); f=packet(P); Ta,Tb=40,240
h3=fit(P,f,Tb,Tb-2*Ta)[0]; x2=fit(P,1j*f,Ta,Ta-T0-r0)[1]; R=Ta-T0-r0; js=np.arange(1,R+1)
def run(mu,n0,j0,N):
    S=np.eye(2*n); S=shear(S,u(h3)/np.sqrt(2),mem(1))
    S=shear(S,-u(vec(P,-Ta,js)@x2[:R])/np.sqrt(2),mem(0))
    m=u(vec(P,n0,[j0])[:,0]); S=S+mu*np.outer(Om(m),m@S)   # M acts at (n0,j0), after slice -Ta
    S=shear(S,-u(vec(P,-Ta+1,js)@x2[R:])/np.sqrt(2),mem(0))
    if N[0]>-T0: S=shear(S,u(f)/np.sqrt(2),mem(1))
    r=u(vec(P,N[0],[N[1]])[:,0])@S; return .5*r@r
for N in ((-Ta+1,14),(-Ta+3,16),(-Ta+3,3),(-Ta+4,11),(5,9)):
    a=run(0,-Ta,10,N); b=run(.7,-Ta,10,N); sp="spacelike" if abs(N[1]-10)>N[0]+Ta else "in M's future"
    print(f"  M at (-{Ta},10), N at {N}: <phi^2> {a:.6f} -> {b:.6f}, change {b-a:+.1e}  ({sp})")
