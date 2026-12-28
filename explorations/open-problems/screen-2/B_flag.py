"""Scout B, Q0182: the flag-space vacua of 2610.08939. Run: OMP_NUM_THREADS=1 python -B B_flag.py (about 3 min)"""
from B_kk import *
from scipy.optimize import brentq
np.set_printoptions(precision=6,suppress=True,linewidth=180)
print("--- Kaehler-Einstein point: Hodge Laplacian on co-closed 2-forms, to compare with Martin and Reall")

sy=system(2.,2.)
# independent-ish check: Hodge Laplacian on 2-forms at KE point, coclosed, (1,1) primitive ; c^2: R_mn=2c^2 g, L^2=2/c^2
c2=2/sy.L2; print('c2',c2)
# Ricci from algebra: R_mn for vector commutator tested through paper eqs
al=sy.al2
print('Ricci paper', (al[0]**2-al[1]**2-al[2]**2+6*al[1]*al[2])/(al[0]*al[1]*al[2]), 'expected 2c2',2*c2)
# Laplacian on p-forms: delta = -(p+1 factor) div ; d d^+ + d^+ d in component norm: use -div
d1,d2=sy.d1,sy.d2; div2,div3=sy.div2,sy.div3
for pq in [(0,0),(1,1),(3,0),(2,2),(3,3)]:
    R,c,NS,N3,N1,N2=spaces(*pq)
    D2=d2.on(R,N3,N2); D3=div3.on(R,N2,N3)
    L=-D3@D2
    if N1.shape[2]:
        X=div2.on(R,N1,N2); L=L-d1.on(R,N2,N1)@X
        u,sv,vh=np.linalg.svd(X); K=vh[(sv>1e-9).sum():].conj().T
    else: K=np.eye(N2.shape[2])
    # d^2=0 check
    chk=abs(D2@d1.on(R,N2,N1)).max() if N1.shape[2] else 0
    # type: J action:  J_mn = -a1 j1 + a2 j2 + a3 j3 with alpha3^2=alpha1^2+alpha2^2 -> signs by which is sum
    e=np.linalg.eigvalsh(K.conj().T@L@K)/c2
    print(pq,'d2=0',chk,'coclosed 2-form lambda/c^2',e)

print("--- AdS-trace Einstein equation, not used to build the operator")

# unused equation: AdS trace part: (m^2 + box6) a = (a G^2 + dG^2)/72, a=-t/3 ; dG^2 = 2 G.dc - 4 G_pqrs t^pp' G_p'qrs
for s in [(2.,2.),(2.87736,6.65331),(3.55091,6.34568),(1.,5.7838)]:
    if s!=(2.,2.): s=(s[0],brentq(lambda y:Sigma(s[0],y),s[1]-.003,s[1]+.003)) if Sigma(s[0],s[1]-.003)*Sigma(s[0],s[1]+.003)<0 else s
    sy=system(*s); G=sy.G; S,A=sy.S,sy.A
    trv=alg(np.array([[np.trace(b) for b in S]]))
    box0=alg(np.eye(6).reshape(1,36))@(sy.n1@sy.n0)
    g3=np.einsum('pqrs,Pqrs->pP',G,G)
    rt=alg(np.array([[(-np.trace(b)/3*sy.G2-4*np.sum(g3*b))/72 for b in S]]))
    rc=alg(np.array([[2*np.sum(G*b)/72 for b in A[4]]]))@sy.d3
    one=np.ones(())
    for pq in [(0,0),(1,1),(2,2)]:
        R,c,NS,N3,N1,N2=spaces(*pq)
        m,inv,vec,nt,_,_=scalars(sy,*pq,vecs=True)
        # zero-weight scalars V^H
        A_=sum(R[k].conj().T@R[k] for k in (6,7)); w,v=np.linalg.eigh(A_); N0=v[:,w<1e-9][:,None,:]
        lhs1=trv.on(R,N0,NS)@vec[:nt]; bx=box0.on(R,N0,N0)
        lhs=(-1/3)*(lhs1*(m/sy.L2)[None,:]+bx@lhs1); rhs=rt.on(R,N0,NS)@vec[:nt]+rc.on(R,N0,N3)@vec[nt:]
        print(np.round(s,4),pq,'residual of unused eq',abs(lhs-rhs).max(),'size',abs(rhs).max(),'lowest',m.real[:4].round(4))

print("--- whole solution curve, one symmetry copy")
best=[]; n=0; comp={}
for th in np.radians(np.linspace(45,90,181)):
    g=np.linspace(0.01,9,3000); P=[(np.exp(r*np.cos(th)),np.exp(r*np.sin(th))) for r in g]
    S=np.array([Sigma(*p) for p in P])
    for i in range(len(g)-1):
        if S[i]*S[i+1]<0:
            r=brentq(lambda r:Sigma(np.exp(r*np.cos(th)),np.exp(r*np.sin(th))),g[i],g[i+1],xtol=1e-14); s=(np.exp(r*np.cos(th)),np.exp(r*np.sin(th)))
            al,q1,q2,q3=solution(*s)
            if q1<-1e-9 or q2<-1e-9: print('no flux',s); continue
            sy=system(*s); n+=1
            a,ia=scalars(sy,1,1); b,ib=scalars(sy,2,2); z,iz=scalars(sy,0,0)
            assert max(ia,ib,iz)<1e-3,(s,ia,ib,iz)
            best.append((a[0].real,b[0].real,z[0].real,s[0],s[1],max(sy.rho[:2]),r))
best=np.array(best); print('points',n,'largest r',best[:,6].max())
print('adjoint: least negative',best[best[:,0].argmax()],'most negative',best[best[:,0].argmin()])
print('27: range',best[:,1].min(),best[:,1].max()); print('singlet range',best[:,2].min(),best[:,2].max())
