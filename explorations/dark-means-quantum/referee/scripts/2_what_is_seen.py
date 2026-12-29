"""Which polarisations of a kick e^{ab} T_ab(P), modulo gauge parts P^a xi^b, are seen by one-particle states?
Rank 6 means every one. Spacelike P for scalars, spin half and light; plus the pair-creation side at timelike P."""
import numpy as np
rng=np.random.default_rng(3); eta=np.diag([-1,1,1,1.])
dot=lambda a,b:a@eta@b
idx=[(a,b) for a in range(4) for b in range(a,4)]
vec=lambda T:np.array([T[a,b] for a,b in idx])           # T with upper indices; T.P=0 leaves at most 6 dims
def frame(P):                                             # orthonormal frame at right angles to spacelike P=(0,0,0,p)
    return np.eye(4)[:3]
def onshell(p,m):   # k with k^2=(k+P)^2=-m^2, P=(0,0,0,p): k_z=-p/2
    kx,ky=rng.normal(size=2)*(1+m); kz=-p/2; return np.array([np.sqrt(m*m+kx*kx+ky*ky+kz*kz),kx,ky,kz])
def scalar(k,kk,m,xi):
    P=kk-k; return np.outer(k,kk)+np.outer(kk,k)-eta*(dot(k,kk)+m*m)+2*xi*(np.outer(P,P)-eta*dot(P,P))
g0=np.block([[np.eye(2),np.zeros((2,2))],[np.zeros((2,2)),-np.eye(2)]]).astype(complex)
sg=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
gam=[g0]+[np.block([[np.zeros((2,2)),s],[-s,np.zeros((2,2))]]) for s in sg]
def u(k,m,s):
    x=np.zeros(4,complex); x[s]=1; sl=gam[0]*k[0]-sum(gam[i+1]*k[i+1] for i in range(3)); return (sl+m*np.eye(4))@x
def dirac(k,kk,m,s,ss):
    K=k+kk; b=u(kk,m,ss).conj()@g0; U=u(k,m,s); j=np.array([b@g@U for g in gam]); return (np.outer(j,K)+np.outer(K,j))/4
def pol(k):
    n=k[1:]/np.linalg.norm(k[1:]); a=np.cross(n,[.3,.5,.81]); a/=np.linalg.norm(a); b=np.cross(n,a); return [np.r_[0,a],np.r_[0,b]]
def light(k,kk,e,ee):
    F=np.outer(k,e)-np.outer(e,k); G=np.outer(kk,ee)-np.outer(ee,kk)
    M=F@eta@G.T; M=(M+M.T); return M-eta*np.trace(eta@F@eta@G.T)/2
def rank(vs): 
    s=np.linalg.svd(np.array([v/np.linalg.norm(v) for v in vs]),compute_uv=False); return int((s>1e-9*s[0]).sum()),s[5]/s[0] if len(s)>5 else 0
print("spacelike P, elastic one-particle elements (6 = everything seen)")
for lab,p2,m,xi in [("scalar minimal, P^2=1",1,1,0),("scalar minimal, P^2=2m^2",2,1,0),("scalar xi=0.1, P^2=2m^2/(1-6xi)",5,1,.1),("scalar xi=1/6, P^2=1",1,1,1/6),("scalar xi=1/6, massless",1,0,1/6),("scalar minimal, massless",1,0,0)]:
    p=np.sqrt(p2); vs=[]
    for _ in range(40):
        k=onshell(p,m); kk=k+[0,0,0,p]; T=scalar(k,kk,m,xi); assert np.abs(T@eta@np.array([0,0,0,p])).max()<1e-9; vs.append(vec(T))
    print(f"  {lab:36s} rank %d  smallest/largest %.1e"%rank(vs))
for p2 in(1.,2.,7.):
    p=np.sqrt(p2); vs=[]
    for _ in range(40):
        k=onshell(p,1); kk=k+[0,0,0,p]
        for s in(0,1):
            for t in(0,1):
                T=dirac(k,kk,1,s,t); assert np.abs(T@eta@np.array([0,0,0,p])).max()<1e-9; vs.append(vec(T))
    print(f"  spin half, P^2={p2}m^2                    rank %d  smallest/largest %.1e"%rank(vs))
vs=[]
for _ in range(40):
    k=onshell(1.,0); kk=k+[0,0,0,1.]
    for e in pol(k):
        for ee in pol(kk):
            T=light(k,kk,e,ee); assert np.abs(T@eta@np.array([0,0,0,1.])).max()<1e-9 and abs(np.trace(T@eta))<1e-9; vs.append(vec(T))
print("  light                                  rank %d  (5 = all but the trace, which is zero as an operator)"%rank(vs)[0])
print("P=0: a constant kick e^{ab}T_ab acts on |k> as e(k,k)/E. Dimension of e for which that's constant on the mass shell:")
for m in(1.,0.):
    A=[]
    for _ in range(60):
        k=rng.normal(size=3); E=np.sqrt(m*m+k@k); q=np.r_[E,k]; A.append([q[a]*q[b]*(1 if a==b else 2)/E for a,b in idx]+[-1])
    s=np.linalg.svd(np.array(A),compute_uv=False); print("  m=%g:"%m,int((s<1e-9*s[0]).sum()),"(the trace, zero for massless matter)" if m==0 else "(none)")
