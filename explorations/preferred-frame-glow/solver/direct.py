"""Method 2, independent of formulas.py: no helicities, no projectors, no spectral functions.
For random pairs, build the 10x10 matrix of eq (C1) or (C8') = (C12), the linearised Einstein operator from
R_munu^(1) (the bracket in eq (10)), and the pair amplitude of T^munu from polarisation vectors or spinors.
Then integrate over two-body phase space and compare with formulas.py. Also checks the average law and
positivity off the pair region."""
import numpy as np, formulas as F
rng=np.random.default_rng(3); eta=np.diag([-1.,1,1,1])
IDX=[(a,b) for a in range(4) for b in range(4)]
SYM=[(a,b) for a in range(4) for b in range(a,4)]
E=np.zeros((16,10))                                  # orthonormal basis of symmetric tensors
for j,(a,b) in enumerate(SYM):
    M=np.zeros((4,4)); M[a,b]=M[b,a]=1; E[:,j]=(M/np.linalg.norm(M)).ravel()
def low(X): return eta@X@eta
def Dinv(p,al,be,c1,model):
    """quadratic form on X^{mu nu} (upper indices), as eq (C1)/(C12)"""
    w,k2=p[0],p[1:]@p[1:]
    Q=np.zeros((10,10)); B=[E[:,j].reshape(4,4) for j in range(10)]
    for i in range(10):
        for j in range(i,10):
            X,Y=B[i],B[j]
            v=al*np.sum(X*low(Y))-be*np.trace(eta@X)*np.trace(eta@Y)
            if model!='cov': v+=2*al*(1+c1)*(X[0,1:]@Y[0,1:])
            if model=='C': v-=2*al*(1+c1)*w*w/k2*X[0,0]*Y[0,0]
            Q[i,j]=Q[j,i]=v
    return Q
def einstein(p):
    """h_{mu nu} (lower) -> G^{mu nu} (upper), momentum space d->ip"""
    pl=eta@p; p2=p@pl; O=np.zeros((10,10))
    for j in range(10):
        h=E[:,j].reshape(4,4); hu=eta@h; tr=np.trace(hu); ph=pl@eta@h
        R=-.5*(np.outer(pl,ph)+np.outer(ph,pl)-np.outer(pl,pl)*tr-p2*h)
        G=R-.5*eta*np.trace(eta@R); O[:,j]=E.T@low(G).ravel()
    return O
def noise(p,al,be,c1,kap,model):
    """N acting on T^{mu nu} (upper, 10-vector) for conserved T; plus average response F"""
    pl=eta@p
    C=np.array([[ (pl@E[:,j].reshape(4,4))[n] for j in range(10)] for n in range(4)])
    B=np.linalg.svd(C)[2][4:].T                      # 6 conserved tensors
    K=B.T@Dinv(p,al,be,c1,model)@B; D=np.linalg.inv(K)
    Oi=np.linalg.pinv(einstein(p),rcond=1e-10)       # G^{..} -> h_{..} up to gauge
    H=B.T@Oi@B
    return B@(H@D@H.T+kap**2*K)@B.T/4, B@H@B.T*kap, np.linalg.eigvalsh(K)
def amps_photon(k1,k2):
    out=[]
    def pol(k):
        n=k[1:]/k[0]; a=np.cross(n,[.3,.5,.81]); a/=np.linalg.norm(a); b=np.cross(n,a)
        return [np.r_[0,a],np.r_[0,b]]
    for e1 in pol(k1):
        for e2 in pol(k2):
            f=np.outer(k1,e1)-np.outer(e1,k1); g=np.outer(k2,e2)-np.outer(e2,k2)
            M=f@eta@g.T; T=M+M.T-.5*eta*np.sum(f*low(g)); out.append(E.T@T.ravel())
    return out
I2=np.eye(2); sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
g0=np.kron(np.diag([1,-1]),I2); gam=[g0]+[np.kron(np.array([[0,1],[-1,0]]),x) for x in sig]
def amps_dirac(k1,k2,m):
    met=np.diag([1.,-1,-1,-1])
    sl=lambda k:sum(gam[a]*met[a,a]*k[a] for a in range(4))
    U=(sl(k1)+m*np.eye(4)); V=(sl(k2)-m*np.eye(4)); q=k1-k2; out=[]
    # sum over spins of A A^* via orthonormal decomposition of the projectors
    u=[U@np.eye(4)[:,i]/np.sqrt(k1[0]+m) for i in (0,1)]; v=[V@np.eye(4)[:,i]/np.sqrt(k2[0]+m) for i in (2,3)]
    for x in u:
        for y in v:
            J=np.array([x.conj()@g0@g@y for g in gam]); T=.25*(np.outer(J,q)+np.outer(q,J)); out.append(E.T@T.ravel())
    return out
def rate_at(P,n,kind,m,al,be,c1,kap,model):
    """rate density at fixed P: (1/8pi) beta <sum |A|^2_N> over directions in the pair frame"""
    w=P[0]; kv=P[1:]; s=w*w-kv@kv; r=np.sqrt(s); N,_,_=noise(P,al,be,c1,kap,model)
    beta=np.sqrt(1-4*m*m/s); x,wx=np.polynomial.legendre.leggauss(n); tot=0
    ez=kv/np.linalg.norm(kv); ex=np.cross(ez,[.1,.7,.2]); ex/=np.linalg.norm(ex); ey=np.cross(ez,ex)
    for c,wc in zip(x,wx):
        for ph in 2*np.pi*np.arange(2*n)/(2*n):
            sn=np.sqrt(1-c*c); d=beta*r/2*(c*ez+sn*np.cos(ph)*ex+sn*np.sin(ph)*ey)
            bst=lambda E0,q:np.r_[(w*E0+kv@q)/r, q+kv*((kv@q)/(r*(w+r))+E0/r)]
            k1,k2=bst(r/2,d),bst(r/2,-d)
            A=amps_photon(k1,k2) if kind=='photon' else amps_dirac(k1,k2,m)
            tot+=wc/2/(2*n)*sum((a.conj()@N@a).real for a in A)
    return tot*beta/(8*np.pi)*(.5 if kind=='photon' else 1)
if __name__=="__main__":
    print("rate density at random P: direct / closed form   (photon, electron m=0.3)")
    worst=0
    for model in ('cov','A','C'):
        for _ in range(4):
            al=np.exp(rng.normal()); be=al*rng.uniform(-1,.24); c1=np.exp(rng.normal()); kap=np.exp(rng.normal())
            kv=rng.normal(size=3); w=np.sqrt(kv@kv+rng.uniform(.5,4)); P=np.r_[w,kv]; k=np.linalg.norm(kv)
            a=rate_at(P,6,'photon',0,al,be,c1,kap,model)/F.dens_photon(w,k,al,be,c1,kap,model)
            b=rate_at(P,6,'dirac',.3,al,be,c1,kap,model)/F.dens_dirac(w,k,.3,al,be,c1,kap,model)
            worst=max(worst,abs(a-1),abs(b-1)); print(f"  {model:4s} s={w*w-k*k:.2f} k={k:.2f}  {a:.8f} {b:.8f}")
    print("  worst mismatch",f"{worst:.1e}")
    print("average law: h = 8piG x response vs Einstein exchange (2/P^2)(T.T' - T T'/2), timelike and spacelike P")
    for _ in range(6):
        P=rng.normal(size=4); P[0]*=3 if _%2 else .3; _,Fm,_=noise(P,1,.1,1,1,'A'); pl=eta@P; p2=P@pl
        th=np.eye(4)-np.outer(P,pl)/p2; X,Y=[th@(lambda z:z+z.T)(rng.normal(size=(4,4)))@th.T for _ in (0,1)]
        l=E.T@X.ravel()@Fm@(E.T@Y.ravel()); r=2/p2*(np.sum(X*low(Y))-.5*np.trace(eta@X)*np.trace(eta@Y))
        print(f"  P^2={p2:+.2f}  ratio {l/r:.8f}")
    print("smallest eigenvalue of D2^-1 on the six conserved directions, 1200 random P (alpha=1):")
    for model,be,c1 in (('cov',.1,0),('A',.1,.5),('A',.3,.5),('C',.1,.5),('C',.3,.5),('C',.34,.5),('C',.1,-.5)):
        lt=[];ls=[]
        for _ in range(1200):
            P=rng.normal(size=4); e=noise(P,1,be,c1,1,model)[2][0]; (lt if P@eta@P<0 else ls).append(e)
        print(f"  {model:4s} beta/alpha={be:.2f} c1={c1:+.1f}:  timelike {'positive' if min(lt)>0 else 'NEGATIVE'}  spacelike {'positive' if min(ls)>0 else 'NEGATIVE'}")
