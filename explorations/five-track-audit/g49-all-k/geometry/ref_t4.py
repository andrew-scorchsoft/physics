"""nested scales: (i) curvature entry bound |R_abcd| s_a s_b s_c s_d and pointwise e*prod s^8 for k=3,4 ;
(ii) coercivity of L ; (iii) metric comparison (*) incl. derivative, non-isolated end (k=3: pair r fixed, third at S)."""
from ref_euler import *
rng=np.random.default_rng(2)
print('(i) |e|*prod s_v^8 (nested, k=3): bounded?')
for r in (1,3,10,30):
    for S in (3,10,30,100):
        m=0
        for _ in range(20):
            d1=rng.normal(size=2)+1j*rng.normal(size=2);d1/=np.linalg.norm(d1);d2=rng.normal(size=2)+1j*rng.normal(size=2);d2/=np.linalg.norm(d2)
            s2=S*r;q=np.array([d1*r/2,-d1*r/2,d2*s2]);q=q-q.mean(0);m=max(m,abs(density(q))*r**8*s2**8)
        print(r,S*r,'%.3g'%m)
print('(ii) min over dirs of <h,Lh>/(sum s^2|h_off|^2+t|h_diag|^2), k=4 nested/balanced')
def Lratio(q,sc):
    z=solve(q);k=len(q);l,b=lin(k,(*z,np.zeros(k,complex)));L=l.conj().T@l
    # weight in the unitary-gauge frame: use simultaneous quasi-diagonal frame (Schur order) => compare spectra sorted
    w=np.sort(np.linalg.eigvalsh(L));p=np.sort(sc.ravel()**2);return (w/p).min(),(w/p).max()
for s1,s2,s3 in ((2,20,200),(5,5,500),(3,300,300),(1,100,1e4),(1,1,1)):
    a=[]
    for _ in range(30):
        g=lambda:(lambda x:x/np.linalg.norm(x))(rng.normal(size=2)+1j*rng.normal(size=2))
        q=np.zeros((4,2),complex);q[1]=q[0]+s1*g();q[2]=q[0]+s2*g();q[3]=q[0]+s3*g();q-=q.mean(0)
        D=np.sqrt((np.abs(q[:,None]-q[None])**2).sum(-1));np.fill_diagonal(D,1);D=np.maximum(D,.5);a.append(Lratio(q,D))
    print(s1,s2,s3,'min %.3g max %.3g'%(min(x[0] for x in a),max(x[1] for x in a)))
def metric(q):
    """hermitian metric g_{ij} in holomorphic coordinates q (k x 2, all, incl. CM flat) by projecting an explicit holomorphic lift"""
    k=len(q);E=np.eye(2*k)
    # lift: A=g diag g^-1: vary diag; d z = g.(e_ii,0,0) in V, then project off im l and im beta^+
    A=np.diag(q[:,0]).astype(complex)
    # recover g by re-solving with tracking
    A,B,x,g=solveg(q);gi=np.linalg.inv(g);l,b=lin(k,(A,B,x,np.zeros(k,complex)))
    V=[]
    for a in range(2):
        for i in range(k):
            v=np.zeros((2,k,k),complex);v[a]=np.outer(g[:,i],gi[i]);V.append(np.concatenate([v.ravel(),np.zeros(2*k)]))
    V=np.array(V).T
    Li=np.linalg.inv(l.conj().T@l);V=V-l@(Li@(l.conj().T@V))
    return V.conj().T@V
def solveg(q,t=1.):
    k=len(q);A=np.diag(q[:,0]).astype(complex);B=np.diag(q[:,1]).astype(complex);x=np.ones(k,complex);G=np.eye(k,dtype=complex);E=mats(k);c=lambda a,b:a@b-b@a
    for it in range(500):
        m=c(A,A.conj().T)+c(B,B.conj().T)+np.outer(x,x.conj())-t*np.eye(k)
        if np.abs(m).max()<1e-13+3e-15*(np.abs(q)**2).max(): break
        cols=np.array([np.concatenate([c(e,A).ravel(),c(e,B).ravel(),e@x]) for e in E]).T
        h=np.linalg.solve(cols.conj().T@cols,-m.ravel()/2).reshape(k,k);h=(h+h.conj().T)/2
        n=np.abs(np.linalg.eigvalsh(h)).max();st=min(1,.8/n) if n>0 else 1
        w,U=np.linalg.eigh(h*st);g=(U*np.exp(w))@U.conj().T;gi=(U*np.exp(-w))@U.conj().T
        A=g@A@gi;B=g@B@gi;x=g@x;G=g@G
    return A,B,x,G
print('(iii) |g-(g_pair+flat)|*S^2 and derivative*S^2, r fixed')
def diff(q):
    g3=metric(q);g2=metric(q[:2]);P=np.zeros((6,6),complex);ix=[0,1,3,4];P[np.ix_(ix,ix)]=g2;P[2,2]=P[5,5]=1
    return g3-P
for r in (.3,1.,4.):
    for S in (10,30,100,300):
        d1=np.array([.6,.8j])*r;d2=np.array([.5+.3j,.7-.4j]);d2=d2/np.linalg.norm(d2)*S
        q=np.array([d1/2,-d1/2,d2],complex);D=diff(q);h=.02*r;e=np.zeros((3,2));e[0,0]=h;dD=(diff(q+e)-diff(q-e))/(2*h)
        dd=(diff(q+e)+diff(q-e)-2*D)/h**2
        print(r,S,'%.3g %.3g %.3g'%(np.abs(D).max()*S**2,np.abs(dD).max()*S**2,np.abs(dd).max()*S**2), 'row3 %.3g'%(np.abs(D[2]).max()*S**2))
