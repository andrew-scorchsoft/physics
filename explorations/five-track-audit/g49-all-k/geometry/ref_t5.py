"""Independent fermion matrix (cohomological/balanced form of S=CQPsi, built from (C.4)-(C.7) structure), nested two-scale k=3 slopes."""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np
c=lambda a,b:a@b-b@a;dg=lambda a:a.conj().T
def herm(k):
    o=[]
    for i in range(k):
        for j in range(i+1,k):
            m=np.zeros((k,k),complex);m[i,j]=m[j,i]=2**-.5;o.append(m);m=np.zeros((k,k),complex);m[i,j]=-1j*2**-.5;m[j,i]=1j*2**-.5;o.append(m)
    for d in range(1,k):
        m=np.diag([1.]*d+[-d]+[0.]*(k-d-1)).astype(complex);o.append(m/np.linalg.norm(m))
    o.append(np.eye(k,dtype=complex)/k**.5);return o
def build(k,B,I,Jd,phi,phib):
    H=herm(k);HT=H[:-1];n=k*k
    flds=[]   # real tangent basis: list of (dB[4],dI,dJd)
    z=lambda:[np.zeros((k,k),complex) for _ in range(4)]+[np.zeros(k,complex),np.zeros(k,complex)]
    for s in range(4):
        for h in (HT if s<2 else H):
            for u in (1,1j):
                f=z();f[s]=u*h;flds.append(f)
    for w in (4,5):
        for i in range(k):
            for u in (1,1j):
                f=z();f[w][i]=u;flds.append(f)
    def lin(X,F):  # antisym/complex-linear polarised pieces
        B1,B2,B3,B4,I,Jd=X;D1,D2,D3,D4,dI,dJ=F;J=Jd.conj();dJJ=dJ.conj()
        o=lambda a,b:np.outer(a,b)
        ER=sum(c(D,dg(b))+c(b,dg(D)) for b,D in zip(X[:4],F[:4]))+o(dI,I.conj())+o(I,dI.conj())-o(dJ,J)-o(Jd,dJJ)
        E1=c(D1,B2)+c(B1,D2)-c(dg(D3),dg(B4))-c(dg(B3),dg(D4))+o(dI,J)+o(I,dJJ)
        E2=-c(D1,B3)-c(B1,D3)-c(dg(D2),dg(B4))-c(dg(B2),dg(D4))
        E3=c(D1,B4)+c(B1,D4)-c(dg(D2),dg(B3))-c(dg(B2),dg(D3))
        EK=D3@I+B3@dI-dg(D4)@Jd-dg(B4)@dJ
        EL=D4@I+B4@dI+dg(D3)@Jd+dg(B3)@dJ
        r=[]
        r+=[np.trace(h@ER).real for h in H]
        for E,b in ((E1,H),(E2,HT),(E3,HT)):
            t=[np.trace(h@E) for h in b];r+=[x.real for x in t]+[x.imag for x in t]
        for E in (EK,EL): r+=list(E.real)+list(E.imag)
        return r
    X=list(B)+[I,Jd];ip=lambda F,G:sum((np.conj(a)*b).sum() for a,b in zip(F,G)).real
    act=lambda h,F:[c(h,f) for f in F[:4]]+[h@F[4],h@F[5]]       # phi action (complex linear)
    dE=np.array([lin(X,F) for F in flds]).T
    lst=np.array([[ip([1j*a for a in act(h,X)],F) for F in flds] for h in H])
    # herm split phi=x9-i x10 : bilinear psi psi : antisymmetric real rep of i*h for Hermitian comps
    def rep(vecs,ac):
        out=0
        for co,h in ((1,(phib+dg(phib))/2),(-1j,1j*(phib-dg(phib))/2*(-1)*(-1))):
            out=out+co*np.array([[ip(F,[1j*a for a in ac(h,G)]) for G in vecs] for F in vecs])
        return out
    PP=rep(flds,act)
    nB=len(flds)
    # chi space: ER(H), E1(H complex), E2,E3(traceless complex), K,L
    chis=[('a',h,1) for h in H]
    vec=[]
    def adrep(bas,h): return np.array([[ (np.trace(a@(1j*c(h,b)))).real for b in bas] for a in bas])
    def phirep(h):
        M=[];
        from scipy.linalg import block_diag
        a=adrep(H,h);at=adrep(HT,h);fr=np.block([[-h.imag,-h.real],[h.real,-h.imag]])
        return block_diag(a,a,a,at,at,at,at,fr,fr)
    hp=(phi+dg(phi))/2;hm=(phi-dg(phi))/(-2j)     # phi=hp - i hm
    CC=phirep(hp)-1j*phirep(hm);EE=adrep(H,hp)-1j*adrep(H,hm)
    nC=dE.shape[0];N=nB+nC+n;M=np.zeros((N,N),complex)
    M[:nB,:nB]=PP;M[nB:nB+nC,:nB]=2*dE;M[:nB,nB:nB+nC]=-2*dE.T;M[nB+nC:,:nB]=lst;M[:nB,nB+nC:]=-lst.T
    M[nB:nB+nC,nB:nB+nC]=CC;M[nB+nC:,nB+nC:]=EE
    assert np.abs(M+M.T).max()<1e-9*np.abs(M).max(),np.abs(M+M.T).max();return M
def conf(k,pos,s,far,rng):
    X=np.zeros((10,k,k),complex)
    for m in range(10):
        g=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k));g=(g+dg(g))/2;X[m]=g/s*(1-np.eye(k))+np.diag(pos[:,m])
    for m in range(4): X[m]-=np.trace(X[m])/k*np.eye(k)
    w=(rng.normal(size=(2,k))+1j*rng.normal(size=(2,k)))/far
    B=[X[0]-1j*X[1],X[2]-1j*X[3],X[4]-1j*X[5],X[6]-1j*X[7]];return B,w[0],w[1],X[8]-1j*X[9],X[8]+1j*X[9]
def run(mode,s1,s2,sd):
    rng=np.random.default_rng(sd);u=lambda d:(lambda v:v/np.linalg.norm(v))(rng.normal(size=d))
    k=3;pos=np.zeros((k,10));far=np.ones(k)
    if mode=='near': d1=np.r_[u(4),np.zeros(6)];d2=np.r_[u(4),np.zeros(6)];pos[1]=pos[0]+s2*d2;pos[2]=pos[0]+s1*d1;pos[:,4:]=rng.normal(size=(k,6))
    if mode=='far': 
        o=np.r_[u(4),u(6)]*s1;pos[0]=o;pos[1]=o+s2*u(10);pos[2]=o+s1*u(10)*.7;far=np.linalg.norm(pos[:,4:],axis=1)
    if mode=='mixed': pos[1]=np.r_[s2*u(4),np.zeros(6)];pos[:2,4:]=rng.normal(size=(2,6));pos[2]=np.r_[u(4),u(6)]*s1;far=np.array([1,1,s1])
    s=np.sqrt(((pos[:,None]-pos[None])**2).sum(-1));np.fill_diagonal(s,1)
    return np.linalg.slogdet(build(k,*conf(k,pos,s,far,rng)))[1]/2
if __name__=='__main__':
    # check: k=1..3 matrix size & slopes
    for mode,(p1,p2) in {'near':(20,4),'far':(8,-8),'mixed':(12,4)}.items():
        g=lambda a,b:np.mean([run(mode,a,b,s) for s in range(12)])
        a=(g(1e5,1e2)-g(1e4,1e2))/np.log(10);b=(g(1e5,1e3)-g(1e5,1e2))/np.log(10)
        print(mode,'outer slope %.3f bound %d | inner slope %.3f bound %d'%(a,p1,b,p2))
