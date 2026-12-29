"""Method B (independent of A): no projectors, no spectral function. Sample two final photons k1,k2 directly, build <k1 e1;k2 e2|T_{mn}|0>
from field strengths F, and get the metric noise by solving the OM Gaussian in an explicit gauge (random axial gauge g^m h_{mn}=0)
from the 10x10 matrix E^T D2^{-1} E built out of the linearised Ricci formula. Also a massive scalar."""
import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
eta=np.diag([-1.,1,1,1]); pi=np.pi
pairs=[(m,n) for m in range(4) for n in range(m,4)]
def einstein(P,h):
    pu=eta@P; p2=P@pu; t=np.trace(eta@h); hp=h@pu
    R=.5*(-(np.outer(P,hp)+np.outer(hp,P))+np.outer(P,P)*t+p2*h); return R-.5*eta*np.trace(eta@R)
def quad(X,Y,al,be,c1):     # direct contraction, X,Y index-down; (C1) written out in components as in (C2)
    tX,tY=np.trace(eta@X),np.trace(eta@Y); XY=np.einsum('ab,ac,bd,cd',X,eta,eta,Y)
    return al*XY-be*tX*tY+2*al*(1+c1)*(X[0,1:]@Y[0,1:])
def photonT(k1,e1,k2,e2):   # index-down T_{mn} amplitude for two outgoing photons (real pol vectors)
    F=lambda k,e: np.outer(k,e)-np.outer(e,k)
    A,B=F(k1,e1),F(k2,e2); C=A@eta@B.T; return (C+C.T)-.5*eta*np.einsum('ab,ac,bd,cd',A,eta,eta,B)
def scalarT(k1,k2,m):       # d_m phi d_n phi - g/2((dphi)^2+m^2phi^2): outgoing => -(k1 k2 + k2 k1)
    c=-(np.outer(k1,k2)+np.outer(k2,k1)); return c-.5*eta*(np.trace(eta@c)+2*m*m)
def hh(P,J,al,be,c1):       # J^T <hh> J for conserved source J/2, axial gauge via random direction elimination
    g=rng.normal(size=4)
    while abs(g@P)<.3*np.linalg.norm(g)*np.linalg.norm(P): g=rng.normal(size=4)   # keep clear of the axial-gauge pole g.p=0
    # gauge n^m h_{mn}=0 : parametrise h in the 6-dim null space
    B=[]
    for (m,n) in pairs:
        h=np.zeros((4,4)); h[m,n]=h[n,m]=1; B.append(h)
    Cst=np.array([(g@h) for h in B]).T; u,sv,vt=np.linalg.svd(Cst); Z=vt[4:]
    H=[sum(z[i]*B[i] for i in range(10)) for z in Z]; Gs=[einstein(P,h) for h in H]
    K=np.array([[quad(a,b,al,be,c1) for b in Gs] for a in Gs])
    Ju=eta@J@eta; j=np.array([.5*np.sum(h*Ju) for h in H]); return j@np.linalg.solve(K,j)
def run(N,al,be,c1,kap,L,field='photon',m=0.):
    s=np.zeros((N,2))
    for i in range(N):
        # sample |k1|,|k2| uniform in the simplex w1+w2<L, isotropic directions
        a,b=np.sort(rng.random(2))*(L-2*m); w1,w2=a+m,(b-a)+m; q1,q2=np.sqrt(w1*w1-m*m),np.sqrt(w2*w2-m*m)
        d=rng.normal(size=(2,3)); d/=np.linalg.norm(d,axis=1)[:,None]
        k1=np.r_[-w1,q1*d[0]]; k2=np.r_[-w2,q2*d[1]]
        # measure: d3k/((2pi)^3 2w)= q w dw dOmega/((2pi)^3 2w); simplex area (L-2m)^2/2 ; 1/2 identical
        jac=.5*((L-2*m)**2/2)*(4*pi)**2*q1*q2/4/(2*pi)**6
        if field=='photon':
            pol=[]
            for dd in d:
                x=np.cross(dd,rng.normal(size=3)); x/=np.linalg.norm(x); pol.append([np.r_[0,x],np.r_[0,np.cross(dd,x)]])
            Ts=[photonT(k1,e,k2,f) for e in pol[0] for f in pol[1]]
        else: Ts=[scalarT(k1,k2,m)]
        P=k1+k2; w=w1+w2
        gh=sum(hh(P,T,al,be,c1) for T in Ts); gd=sum(.25*kap**2*quad(T,T,al,be,c1) for T in Ts)
        s[i]=[jac*gh,jac*gd]
    return s.mean(0),s.std(0)/np.sqrt(N)
if __name__=='__main__':
    import method_a_projectors as A
    cases=[((1,0,-1),'photon',0),((1,.2,1),'photon',0),((2,-3,10),'photon',0),((1,.2,1),'scalar',1.)]
    for args,f,m in ([cases[int(sys.argv[1])-1]] if len(sys.argv)>1 else cases):
        L=4. if m else 1.
        mu,er=run(20000,*args,1.,L,f,m); W=A.Wphoton if f=='photon' else A.Wscalar(m,0.)
        a=A.rates(W,*args,1.,L,smin=4*m*m)[:2]; print(f,args,'MC',mu,'+-',er,' A',a,' pull',(mu-a)/er)
