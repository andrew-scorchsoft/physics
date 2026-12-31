# k=2, N=1 (and N=2) on-shell supersymmetry check of the D(-1)/D3 matrix model, all terms (1 and 3 fermions).
import numpy as np, itertools, sys
rng=np.random.default_rng(7)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
one=np.eye(2,dtype=complex)
sig=[one]+[1j*x for x in s]; sigb=[one]+[-1j*x for x in s]     # SWY App A
def eps(i,j,k): return (i-j)*(j-k)*(k-i)/2
eta=np.zeros((3,4,4)); etab=np.zeros((3,4,4))
for a in range(3):
    for m in range(3):
        for n in range(3): eta[a,m,n]=etab[a,m,n]=eps(a,m,n)
    eta[a,3,a]=1; eta[a,a,3]=-1; etab[a,3,a]=-1; etab[a,a,3]=1
Sig=[eta[a].astype(complex) for a in range(3)]+[1j*etab[a] for a in range(3)]
Sigb=[-eta[a].astype(complex) for a in range(3)]+[1j*etab[a] for a in range(3)]
for a in range(6):
    for b in range(6): assert np.allclose(Sig[a]@Sigb[b]+Sig[b]@Sigb[a],2*(a==b)*np.eye(4))
Sig=np.array(Sig);Sigb=np.array(Sigb);sig=np.array(sig);sigb=np.array(sigb);tau=np.array(s)
eu=np.array([[0,1],[-1,0]],complex); ed=-eu        # eps^{12}=1 ; eps^{1.2.}=-1
# SU(2)_R covariant triplet tensor from sigmabar^{mu nu}: sigb^{mn}= i E^c tau^c
E=np.zeros((3,4,4),complex)
for m in range(4):
    for n in range(4):
        sb=.5*(sigb[m]@sig[n]-sigb[n]@sig[m])
        for c in range(3): E[c,m,n]=np.sum(tau[c]*sb)/2/1j   # tau_ad^bd sb^ad_bd (index positions matter)
print('E^c_{mn} real antisym, |E|^2=',np.round((E*E).sum().real,6),'; c=3 comp:\n',E[2].real)
C=1.7
def setup(k,N):
    def H(): x=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)); return x+x.conj().T
    B=dict(a=np.array([H() for _ in range(4)])/2,x=np.array([H() for _ in range(6)])/2,
      w=rng.normal(size=(2,k,N))+1j*rng.normal(size=(2,k,N)),wb=rng.normal(size=(2,N,k))+1j*rng.normal(size=(2,N,k)))
    # wb[ad] carries UPPER dotted index (conjugate of w)
    return B
def com(A,B): return np.einsum('mij,njk->mnik',A,B)-np.einsum('nij,mjk->mnik',B,A)
def mom(B,kap): 
    W=np.einsum('ais,cba,bsj->cij',B['w'],tau,B['wb'])
    return W, kap*1j*np.einsum('cmn,mnij->cij',E,com(B['a'],B['a']))
def V(B,kap):
    x,a,w,wb=B['x'],B['a'],B['w'],B['wb']
    xx=com(x,x); xa=com(x,a); W,A=mom(B,kap); M=W+A
    x2=np.einsum('mij,mjk->ik',x,x)
    return -2*C*np.einsum('mnij,mnji',xx,xx)-np.einsum('mnij,mnji',xa,xa)+np.einsum('asi,ij,ajs',wb,x2,w)+np.einsum('cij,cji',M,M)/(16*C)
# fermions: la[ad,A,i,j] lower ad; th[al,A,i,j] lower al; mu[A,i,s]; mb[A,s,i]
def comm(X,Y): return X@Y-Y@X
def Y(B,f,g,c,sl,st,sw):
    """bilinear form f..g in printed order; c=(cll,ctt,ca,cm,c1,c2)"""
    x,a,w,wb=B['x'],B['a'],B['w'],B['wb']
    lu=lambda la: sl*np.einsum('ab,bAij->aAij',ed,la); tu=lambda th: st*np.einsum('ab,bAij->aAij',eu,th)
    wbl=sw*np.einsum('ab,bsi->asi',ed,wb)       # wbar lower
    r=0
    xg=np.einsum('mij,bBjk->mbBik',x,lu(g['la']))-np.einsum('bBij,mjk->mbBik',lu(g['la']),x)
    r+=c[0]*np.einsum('mAB,aAij,maBji',Sigb,f['la'],xg)
    tg=np.einsum('mij,bBjk->mbBik',x,g['th'])-np.einsum('bBij,mjk->mbBik',g['th'],x)
    r+=c[1]*np.einsum('mAB,aAij,maBji',Sig,tu(f['th']),tg)
    aa=np.einsum('mab,mij->abij',sig,a); tf=tu(f['th'])
    ta=np.einsum('aAij,abjk->Abik',tf,aa)-np.einsum('abij,aAjk->Abik',aa,tf)
    r+=c[2]*np.einsum('Abij,bAji',ta,lu(g['la']))
    r+=c[3]*np.einsum('mAB,Asi,mij,Bjs',Sig,f['mb'],x,g['mu'])      # mub^A chi mu^B
    r+=c[4]*np.einsum('Asi,aAij,ajs',f['mb'],lu(g['la']),w)         # mub w la  (order mub,la)
    # wbar mu la : order mu, la
    r+=c[5]*np.einsum('asi,Ajs,aAij',wbl,f['mu'],lu(g['la']))
    return r
NP=12
def bosvar(n,xi,f,B):
    z={q:np.zeros_like(v,dtype=complex) for q,v in B.items()}
    if n==0: z['a']=.5*np.einsum('mba,bA,aAij->mij',sigb,xi,f['th'])
    if n==1: z['w']=np.einsum('aA,Ais->ais',xi,f['mu'])
    if n==2: z['wb']=np.einsum('ab,bA,Asi->asi',ed,xi,f['mb'])
    if n==3: z['x']=np.einsum('mAB,aA,ab,bBij->mij',Sigb,xi,ed,f['la'])
    return z
def fervar(n,xi,B,kap,k,N):
    z=dict(la=np.zeros((2,4,k,k),complex),th=np.zeros((2,4,k,k),complex),mu=np.zeros((4,k,N),complex),mb=np.zeros((4,N,k),complex))
    x,a,w,wb=B['x'],B['a'],B['w'],B['wb']
    if n==4: z['th']=np.einsum('mAB,mnij,nab,bc,cB->aAij',Sigb,com(x,a),sig,ed,xi)
    if n==5: z['mu']=np.einsum('mAB,bB,ba,mij,ajs->Ais',Sigb,xi,ed,x,w)
    if n==6: z['mb']=np.einsum('mAB,asi,mij,aB->Asj',Sigb,wb,x,xi)
    if n==7: z['la']=np.einsum('mAB,nBD,aD,mnij->aAij',Sig,Sigb,xi,com(x,x))
    W,A=mom(B,kap)
    if n==8: z['la']=np.einsum('cab,bA,cij->aAij',tau,xi,W)
    if n==9: z['la']=np.einsum('cab,bA,cij->aAij',tau,xi,A)
    if n==10: z['la']=np.einsum('aA,bis,bsj->aAij',xi,w,wb)
    if n==11: z['la']=np.einsum('bA,bis,asj->aAij',xi,w,np.einsum('ab,bsj->asj',ed,wb)) # spare structure (redundant)
    return z
def rf(k,N):
    g=lambda *sh: rng.normal(size=sh)+1j*rng.normal(size=sh)
    return dict(la=g(2,4,k,k),th=g(2,4,k,k),mu=g(4,k,N),mb=g(4,N,k))
def matrix(c,kap,sg,k=2,N=1,n1=40,n3=25,cubic=True):
    rows=[]
    for _ in range(n1):
        B=setup(k,N); xi=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4)); f=rf(k,N); r=np.zeros(NP,complex)
        for n in range(4):
            d=bosvar(n,xi,f,B); g=lambda h:V({q:B[q]+h*d[q] for q in B},kap)
            r[n]=(8*(g(1)-g(-1))-(g(2)-g(-2)))/12
        for n in range(4,NP):
            v=fervar(n,xi,B,kap,k,N); r[n]=Y(B,v,f,c,*sg)-Y(B,f,v,c,*sg)
        rows.append(r/np.linalg.norm(r))
    if cubic:
      for _ in range(n3):
        B0=setup(k,N); xi=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4)); F=[rf(k,N) for _ in range(3)]; r=np.zeros(NP,complex)
        for p,sn in (((0,1,2),1),((1,2,0),1),((2,0,1),1),((1,0,2),-1),((0,2,1),-1),((2,1,0),-1)):
            for n in range(4):
                r[n]+=sn*Y(bosvar(n,xi,F[p[2]],B0),F[p[0]],F[p[1]],c,*sg)
        rows.append(r/np.linalg.norm(r))
    M=np.array(rows); sc=np.linalg.norm(M,axis=0); return M/np.where(sc==0,1,sc),sc
def test(c,kap,sg,**kw):
    M,sc=matrix(c,kap,sg,**kw); M=M[:,:11]; u,s_,v=np.linalg.svd(M); return s_[-1]/s_[0],s_[-2]/s_[0],v[-1].conj()/sc[:11]
if __name__=='__main__':
    # printed (4.11): 2C*S_G+S_K+S_D ; c1: i mub^A w_ad la^ad ; c2: i wbar_ad mu^A la^ad
    ca_printed=-1.
    # printed "-[theta^{aA},a] lambda^ad": matches our ta ordering
    pr=lambda f:( -C*f, -1*f, ca_printed*f, -2j, 1j, 1j)
    best={}
    print('smallest singular value ratio (0 => a supersymmetry exists); f multiplies the three adjoint-fermion terms')
    for f in (1,-1,1j,-1j):
        for kap in (1,-1):
            for sg in itertools.product((1,-1),repeat=3):
                r=test(pr(f),kap,sg); 
                print('f=',f,'kappa=',kap,'signs(lambda,theta,wbar)=',sg,'%.2e %.2e'%r[:2],'<== SUSY' if r[0]<1e-10 else '')
