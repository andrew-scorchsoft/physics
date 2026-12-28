import numpy as np, itertools, sys
from scipy.linalg import expm
from cones import fwd,bwd,analyse
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
n=10; N=2**n
layers=[[(2,3),(4,5),(6,7)],[(1,2),(3,4),(5,6),(7,8)]]
Ip=[0,1]
I,e,intr,estar,Z=analyse(layers,n,set(Ip))
I=sorted(I); e=sorted(e); intr=sorted(intr); estar=sorted(estar); Z=sorted(Z)
assert not set(Z)&set(estar)
def op1(g,i):  # single-site op on qubit i (qubit 0 = most significant)
    return np.kron(np.kron(np.eye(2**i),g),np.eye(2**(n-i-1)))
def op2(g,i,j):  # i<j adjacent
    assert j==i+1
    return np.kron(np.kron(np.eye(2**i),g),np.eye(2**(n-j-1)))
def applyop(g,S,M):
    other=[i for i in range(n) if i not in S]
    p=np.transpose(M.reshape([2]*n+[-1]),S+other+[n]).reshape(2**len(S),-1)
    p=(g@p).reshape([2]*n+[-1])
    return np.transpose(p,list(np.argsort(S+other))+[n]).reshape(M.shape)
def haar(d,scale):
    H=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); H=(H+H.conj().T)/2
    return expm(1j*scale*H)
mode=sys.argv[2] if len(sys.argv)>2 else "haar"
U=np.eye(N,dtype=complex)
for L in layers:
    for (a,b) in L:
        if mode=="haar":
            Q,R=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))); g=Q
        else: g=haar(4,float(mode))
        U=applyop(g,[a,b],U)
def g_of(xi):
    th=np.linalg.norm(xi); 
    if th==0: return np.eye(2)
    return expm(1j*(xi[0]*sx+xi[1]*sy+xi[2]*sz)/2)
def A_on(xi,S):
    g=g_of(xi); M=np.eye(1)
    for i in range(n): M=np.kron(M,g if i in S else np.eye(2))
    return M
xiscale=float(sys.argv[3]) if len(sys.argv)>3 else 0.6
xi=rng.normal(size=3); xi*=xiscale/np.linalg.norm(xi)
xip=rng.normal(size=3); xip*=xiscale/np.linalg.norm(xip)
gg=g_of(xi)@g_of(xip)@np.linalg.inv(g_of(xi))@np.linalg.inv(g_of(xip))
# rotation angle gamma of commutator (SO(3)); SU(2) element has eigenvalues e^{+-i gamma/2}
ev=np.linalg.eigvals(gg); gam=2*abs(np.angle(ev[0]))
ang=np.arccos(np.dot(xi,xip)/np.linalg.norm(xi)/np.linalg.norm(xip))
pred=4*np.arcsin(np.sin(np.linalg.norm(xi)/2)*np.sin(np.linalg.norm(xip)/2)*np.sin(ang))
print("gamma",gam,"formula",pred,"|xi x xi'|",np.linalg.norm(np.cross(xi,xip)))
# axis nhat: gg = exp(i gam/2 nhat.sigma)
Hn=-1j*(gg-np.trace(gg)/2*np.eye(2))  # = sin(gam/2) nhat.sigma
nvec=np.real([np.trace(Hn@s)/2 for s in (sx,sy,sz)]); 
if np.linalg.norm(nvec)>0: nvec/=np.linalg.norm(nvec)
Ud=U.conj().T
W=U@A_on(xi,I)@Ud; Wp=U@A_on(xip,I)@Ud
k=len(Ip)
Jn=sum(applyop((nvec[0]*sx+nvec[1]*sy+nvec[2]*sz)/2,[i],np.eye(N,dtype=complex)) for i in Ip)
evJ,VJ=np.linalg.eigh(Jn)
h=np.clip(2*evJ/np.sqrt(k),-1,1)
hJ=VJ@np.diag(h)@VJ.conj().T
T=U@hJ@Ud
# tau(h e^{i gam J}) on I' only: use spectrum of J on k spins
def tau_on_Ip(f):
    vals=[]
    for bits in itertools.product([0,1],repeat=k):
        m=sum(0.5 if x==0 else -0.5 for x in bits); vals.append(f(m))
    return np.mean(vals)
tauhe=tau_on_Ip(lambda m: np.clip(2*m/np.sqrt(k),-1,1)*np.exp(1j*gam*m))
t=gam*np.sqrt(k)
print("t",t,"|tau(h e^{igJ})|",abs(tauhe),"0.07t",0.07*t)
def bits_of(b): return [(b>>(n-1-i))&1 for i in range(n)]
def reduced(psi,keep):
    psi=psi.reshape([2]*n); other=[i for i in range(n) if i not in keep]
    p=np.transpose(psi,keep+other).reshape(2**len(keep),-1)
    return p@p.conj().T
def unitary_mapping(theta,target):
    # unitary Y with Y theta = target (both unit), via Householder-like reflection with phase
    ph=np.vdot(target,theta); ph=ph/abs(ph) if abs(ph)>1e-14 else 1
    v=theta*np.conj(ph)  # now <target|v> real >=0
    w=v-target
    if np.linalg.norm(w)<1e-14: R=np.eye(len(theta))
    else:
        w/=np.linalg.norm(w); R=np.eye(len(theta))-2*np.outer(w,w.conj())
    return R*np.conj(ph)  # R v = target -> R theta conj? check below
def applyY(Y,S,vec):
    other=[i for i in range(n) if i not in S]
    p=np.transpose(vec.reshape([2]*n),S+other).reshape(2**len(S),-1)
    p=(Y@p).reshape([2]*n)
    return np.transpose(p,np.argsort(S+other)).reshape(N)
def embed(Y,S):
    # operator on subset S (sorted) of qubits
    d=2**len(S); other=[i for i in range(n) if i not in S]
    M=np.kron(Y,np.eye(2**len(other))).reshape([2]*(2*n))
    perm=S+other
    inv=np.argsort(perm)
    M=np.transpose(M,list(inv)+[n+x for x in inv])
    return M.reshape(N,N)
cacheY={}; cacheR={}
def getY(Wm,b,tag):
    bb=bits_of(b); key=(tag,tuple(bb[i] for i in estar))
    psi=Wm[:,b]
    rho=reduced(psi,e)
    w,v=np.linalg.eigh(rho); theta=v[:,-1]
    j0=np.argmax(abs(theta)); theta=theta*abs(theta[j0])/theta[j0]
    if key in cacheR: assert np.allclose(cacheR[key],rho,atol=1e-10),"rho_e depends on bits outside e*"
    cacheR[key]=rho
    if w[-1]-w[-2]<1e-9: print("degenerate top eigenvalue",w[-2:])
    tgt=np.zeros(2**len(e),complex); idx=int("".join(str(bb[i]) for i in e),2); tgt[idx]=1
    Y=unitary_mapping(theta,tgt)
    assert np.allclose(Y@theta,tgt) and np.allclose(Y.conj().T@Y,np.eye(len(Y)))
    if key in cacheY[tag] if tag in cacheY else False:
        assert np.allclose(cacheY[tag][key],Y,atol=1e-6),"Y depends on bits outside e*"
    cacheY.setdefault(tag,{})[key]=Y
    return Y
def eps_of(Wm,b):
    bb=bits_of(b); psi=Wm[:,b].reshape([2]*n)
    sl=tuple(bb[i] if i in intr else slice(None) for i in range(n))
    return 1-np.linalg.norm(psi[sl])**2
viol=[]; rows={}
maxcomm=0
Wd=W.conj().T; Wpd=Wp.conj().T; Td=T.conj().T
for b in range(N):
    eps=eps_of(W,b); epsp=eps_of(Wp,b); delta=eps+epsp
    Y=getY(W,b,'x'); Yp=getY(Wp,b,'y')
    vb=np.zeros(N,complex); vb[b]=1
    K=lambda v: applyY(Y,e,W@v); Kd=lambda v: Wd@applyY(Y.conj().T,e,v)
    Kp=lambda v: applyY(Yp,e,Wp@v); Kpd=lambda v: Wpd@applyY(Yp.conj().T,e,v)
    kap=K(vb)[b]; kapp=Kp(vb)[b]
    assert abs(kap)**2>=1-3*eps-1e-10 and abs(kapp)**2>=1-3*epsp-1e-10
    Cb=K(Kp(Kd(Kpd(vb))))
    if b%97==0:
        TCb=T@Cb; CTb=K(Kp(Kd(Kpd(T@vb)))); maxcomm=max(maxcomm,np.abs(TCb-CTb).max())
    eta=np.linalg.norm(Kd(T@vb)-T@Kd(vb)); etap=np.linalg.norm(Kpd(T@vb)-T@Kpd(vb))
    tb=Td@vb
    TCbb=np.vdot(tb,Cb); lhs=abs(TCbb-T[b,b]); rhs=33*delta+0.5*(eta**2+etap**2)
    if lhs>rhs+1e-10: viol.append((b,lhs,rhs))
    bb=bits_of(b); key=tuple(bb[i] for i in range(n) if i not in Z)
    rows.setdefault(key,[]).append((delta,eta**2,etap**2,TCbb,Cb[b],T[b,b]))
print("max|[T,C]|",maxcomm,"pointwise (5) violations",len(viol))
worst=1e9; qs=[]; etamax=0; ratio=1e9
for key,L in rows.items():
    L=np.array(L)
    Ed=np.mean(L[:,0].real); Eeta=np.mean(L[:,1].real); Eetap=np.mean(L[:,2].real)
    ETC=np.mean(L[:,3]); EC=np.mean(L[:,4]); ET=np.mean(L[:,5])
    q=ETC/tauhe; 
    # check (3): EC = q tau(e^{igJ})
    taue=tau_on_Ip(lambda m: np.exp(1j*gam*m))
    assert abs(EC-q*taue)<1e-8, (EC,q*taue)
    assert abs(ET)<1e-10
    etamax=max(etamax,Eeta,Eetap)
    lhs=abs(q)*abs(tauhe); rhs=33*Ed+0.5*(Eeta+Eetap)
    worst=min(worst,rhs-lhs); qs.append(abs(q)); ratio=min(ratio,Ed/t)
print("identity (3) ok; min over b_Zc of [33E delta+1/2E eta^2 - |q||tau|] =",worst)
print("max E_Z eta^2",etamax,"|xi|^2",xiscale**2,"min E_Z delta/t",ratio,"range|q|",min(qs),max(qs))
