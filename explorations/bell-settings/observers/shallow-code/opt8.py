import numpy as np, itertools, sys
from scipy.linalg import expm
from scipy.optimize import minimize
from cones import analyse
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
n=8; N=2**n
layers=[[(0,1),(2,3),(4,5),(6,7)],[(1,2),(3,4),(5,6)]]
Ip=[0,1]; k=2
I,e,intr,estar,Z=[sorted(x) for x in analyse(layers,n,set(Ip))]
gates=[g for L in layers for g in L]
def applyop(g,S,M):
    other=[i for i in range(n) if i not in S]
    p=np.transpose(M.reshape([2]*n+[-1]),S+other+[n]).reshape(2**len(S),-1)
    p=(g@p).reshape([2]*n+[-1])
    return np.transpose(p,list(np.argsort(S+other))+[n]).reshape(M.shape)
basis=[]
for a in range(4):
    for b in range(4):
        P=[np.eye(2),sx,sy,sz]; basis.append(np.kron(P[a],P[b]))
def build(params):
    U=np.eye(N,dtype=complex)
    for gi,(a,b) in enumerate(gates):
        H=sum(params[16*gi+j]*basis[j] for j in range(16))
        U=applyop(expm(1j*H),[a,b],U)
    return U
def g_of(xi): return expm(1j*(xi[0]*sx+xi[1]*sy+xi[2]*sz)/2)
def A_on(xi,S):
    M=np.eye(1)
    for i in range(n): M=np.kron(M,g_of(xi) if i in S else np.eye(2))
    return M
def bits(b): return [(b>>(n-1-i))&1 for i in range(n)]
B=np.array([bits(b) for b in range(N)])
def evaluate(U,xi,xip):
    gg=g_of(xi)@g_of(xip)@np.linalg.inv(g_of(xi))@np.linalg.inv(g_of(xip))
    gam=2*abs(np.angle(np.linalg.eigvals(gg)[0]))
    Hn=-1j*(gg-np.trace(gg)/2*np.eye(2)); nv=np.real([np.trace(Hn@s)/2 for s in (sx,sy,sz)]); nv/=np.linalg.norm(nv)
    Ud=U.conj().T; W=U@A_on(xi,I)@Ud; Wp=U@A_on(xip,I)@Ud
    Jn=sum(applyop((nv[0]*sx+nv[1]*sy+nv[2]*sz)/2,[i],np.eye(N,dtype=complex)) for i in Ip)
    ev,V=np.linalg.eigh(Jn); T=U@V@np.diag(np.clip(2*ev/np.sqrt(k),-1,1))@V.conj().T@Ud
    ms=[sum(0.5 if x==0 else -0.5 for x in bb) for bb in itertools.product([0,1],repeat=k)]
    tauhe=np.mean([np.clip(2*m/np.sqrt(k),-1,1)*np.exp(1j*gam*m) for m in ms]); t=gam*np.sqrt(k)
    def apY(Y,v):
        other=[i for i in range(n) if i not in e]
        p=np.transpose(v.reshape([2]*n),e+other).reshape(2**len(e),-1)
        return np.transpose((Y@p).reshape([2]*n),np.argsort(e+other)).reshape(N)
    def Yof(Wm,b):
        psi=Wm[:,b].reshape([2]*n); other=[i for i in range(n) if i not in e]
        p=np.transpose(psi,e+other).reshape(2**len(e),-1); rho=p@p.conj().T
        w,v=np.linalg.eigh(rho); th=v[:,-1]
        tg=np.zeros(len(th),complex); tg[int("".join(str(B[b][i]) for i in e),2)]=1
        ph=np.vdot(tg,th); ph=ph/abs(ph) if abs(ph)>1e-14 else 1
        vv=th*np.conj(ph); ww=vv-tg
        R=np.eye(len(th)) if np.linalg.norm(ww)<1e-14 else np.eye(len(th))-2*np.outer(ww/np.linalg.norm(ww),(ww/np.linalg.norm(ww)).conj())
        return R*np.conj(ph)
    def eps(Wm,b):
        psi=Wm[:,b].reshape([2]*n); sl=tuple(B[b][i] if i in intr else slice(None) for i in range(n))
        return 1-np.linalg.norm(psi[sl])**2
    Wd=W.conj().T; Wpd=Wp.conj().T; Td=T.conj().T
    rows={}
    for b in range(N):
        Y=Yof(W,b); Yp=Yof(Wp,b); vb=np.zeros(N,complex); vb[b]=1
        K=lambda v: apY(Y,W@v); Kd=lambda v: Wd@apY(Y.conj().T,v)
        Kp=lambda v: apY(Yp,Wp@v); Kpd=lambda v: Wpd@apY(Yp.conj().T,v)
        d=eps(W,b)+eps(Wp,b)
        Cb=K(Kp(Kd(Kpd(vb))))
        eta2=np.linalg.norm(Kd(T@vb)-T@Kd(vb))**2+np.linalg.norm(Kpd(T@vb)-T@Kpd(vb))**2
        key=tuple(B[b][i] for i in range(n) if i not in Z)
        rows.setdefault(key,[]).append((d,eta2,np.vdot(Td@vb,Cb)))
    slack=1e9; ratio=1e9
    for L in rows.values():
        L=np.array(L); Ed=L[:,0].real.mean(); Ee=L[:,1].real.mean(); q=L[:,2].mean()/tauhe
        slack=min(slack,33*Ed+0.5*Ee-abs(q)*abs(tauhe)); ratio=min(ratio,Ed/t)
    return slack,ratio
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1]))
    xi=np.array([0.5,0,0]); xip=np.array([0,0,0.5])
    best=(1e9,None)
    for rep in range(3):
        p0=rng.normal(size=16*len(gates))*0.5
        f=lambda p: evaluate(build(p),xi,xip)[1]
        r=minimize(f,p0,method="Powell",options={"maxfev":400,"xtol":1e-2,"ftol":1e-3})
        s,ra=evaluate(build(r.x),xi,xip)
        print("rep",rep,"min E_Z delta/t",ra,"slack of averaged (5)",s,flush=True)
