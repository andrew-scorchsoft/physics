"""Referee 1. (a) Can a free quotient remove the unstable modes? (b) The torus solutions missing from the list. About 1 min.
Uses the scout's operator in ../../open-problems/screen-2/B_kk.py, which referee-1-flag8.py reproduces on the flag space with separate code.
A quotient is allowed only if the map keeps the two-form omega=*G. Then G -> (det) G, as M-theory needs, and c_mnp picks up the same sign."""
import os, sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../open-problems/screen-2'))
from B_kk import *
import B_kk
from scipy.linalg import expm
np.set_printoptions(precision=4,suppress=True,linewidth=170)
SU3F=f
e3=np.zeros((3,3,3))
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]: e3[i,j,k]=1; e3[i,k,j]=-1
def su2(l):
    m=np.arange(-l,l+1); Jp=np.diag(np.sqrt(l*(l+1)-m[:-1]*(m[:-1]+1)),-1); Jx=(Jp+Jp.T)/2; Jy=(Jp-Jp.T)/2j; Jz=np.diag(m).astype(complex)
    return np.array([-1j*Jx,-1j*Jy,-1j*Jz])
def parity(sy,sp,gen,F,eps=-1,ang=np.pi):
    R,c,NS,N3,N1,N2=sp; n=expm(ang*R[gen]); ad=expm(ang*F[:,gen,:]); g=ad[:6,:6]
    def act(N,B,k):
        if N.shape[2]==0: return np.zeros((0,0))
        X=np.tensordot(N,B,axes=([1],[0])); X=np.einsum('vw,w...->v...',n,X)
        for r in range(k): X=np.moveaxis(np.tensordot(X,g,axes=([2+r],[1])),-1,2+r)
        Y=X.reshape(X.shape[0],X.shape[1],-1)@B.reshape(B.shape[0],-1).T; return np.einsum('vbn,vmb->nm',N.conj(),Y)
    old=B_kk.spaces; B_kk.spaces=lambda p,q:sp
    m,inv,vec,nt,_,_=B_kk.scalars(sy,0,0,vecs=True); B_kk.spaces=old
    WS,W3=act(NS,sym_basis(),2),act(N3,antisym_basis(3),3); nc=len(W3)
    Wt=np.block([[WS,np.zeros((nt,nc))],[np.zeros((nc,nt)),eps*W3]])
    Mtt,Mtc,Mct,Mcc=sy.M; M=np.block([[Mtt.on(R,NS,NS),Mtc.on(R,NS,N3)],[Mct.on(R,N3,NS),Mcc.on(R,N3,N3)]])
    com=abs(Wt@M-M@Wt).max(); assert com<1e-6,com
    out=[];i=0
    while i<len(m) and m[i].real<-1:
        j=i
        while j<len(m) and abs(m[j]-m[i])<1e-6: j+=1
        Q,_=np.linalg.qr(vec[:,i:j]); out.append((round(float(m[i].real),4),np.linalg.eigvals(Q.conj().T@Wt@Q).real.round(2).tolist())); i=j
    return out

F3=np.zeros((9,9,9)); idx=[(0,1,6),(2,3,7),(4,5,8)]
for t in idx: F3[np.ix_(t,t,t)]=e3
def rep(ls,n):                       # SU(2)^k rep in an n-generator algebra, generators idx[q]
    out=np.zeros((n,)+(int(np.prod([2*l+1 for l in ls])),)*2,complex)
    for q,l in enumerate(ls):
        for i in range(3):
            X=np.eye(1)
            for r,m in enumerate(ls): X=np.kron(X,su2(m)[i] if r==q else np.eye(2*m+1))
            out[idx[q][i]]=X
    return out
new={2:0,3:1,4:2,5:3,0:6,1:7,6:8,7:9}
def cp2(n):
    G=np.zeros((n,n,n)); p=[new[i] for i in range(8)]; G[np.ix_(p,p,p)]=SU3F; return G
def su3rep(pq,n):
    R=irrep(*pq)[0]; out=np.zeros((n,)+R.shape[1:],complex)
    for a_ in range(8): out[new[a_]]=R[a_]
    return out
def sp_(R,F): return (R,0,equivG(R,sym_basis(),F),equivG(R,antisym_basis(3),F),equivG(R,np.eye(6),F),equivG(R,antisym_basis(2),F))
def low(sy,R,F,k=0.):
    S=R.astype(complex).copy(); S[4]+=1j*k*np.eye(R.shape[1]); m,inv=spec(sy,sp_(S,F)); assert inv<1e-6; return float(m.real[0]) if len(m) else 99.
if __name__=='__main__':
    print('1. flag/Z2: right action of a Weyl reflection, which keeps omega when alpha1=alpha2 and f1=-f2, s=(12+-2 sqrt31)/5')
    for s in ((12-2*31**.5)/5,(12+2*31**.5)/5):
        sy=system(s,s)
        for pq in [(0,0),(1,1),(2,2)]: print('  s=%.4f'%s,pq,'(mass, parity) below -1:',parity(sy,spaces(*pq),4,f,ang=np.pi/2))
    print('2. S2xS2xRP2 with no omega on the third factor')
    for x in (.72,.85,1.):
        w=np.array([1.,x,0.]); Rr=np.array([2*x*x-1,2-x*x,2+2*x*x])/6; sy=make(F3,np.repeat(1/np.sqrt(Rr),2),w); assert sy.err<1e-9
        print('  w2/w1=',x,'singlet:',parity(sy,sp_(rep((0,0,0),9),F3),4,F3))
    G=cp2(11); t=(4,5,10); G[np.ix_(t,t,t)]=e3; b=np.diag(GeoG(G,[1]*6).ricci()); sy=make(G,np.array([np.sqrt(b[0]*6)]*4+[np.sqrt(b[4]*1.5)]*2),(1.,1.,0.)); assert sy.err<1e-9
    print('3. CP2xRP2 singlet:',parity(sy,sp_(np.zeros((11,1,1),complex),G),4,G),' 8:',parity(sy,sp_(su3rep((1,1),11),G),4,G))
    G=cp2(10); b=np.diag(GeoG(G,[1]*6).ricci()); sy=make(G,np.array([np.sqrt(b[0]/1.5)]*4+[1.,1.]),(1.,1.,2.)); print('4. CP2xT2: field equations to %.0e'%sy.err,'L^2',sy.L2)
    ks=(0,.1,.3,.6,1.,1.5,2.5)
    for pq in [(0,0),(1,1),(3,0),(2,2)]: print('  ',pq,'lowest at torus momentum',ks,':',[round(low(sy,su3rep(pq,10),G,k),4) for k in ks])
    F2=F3[:8,:8,:8]; sy=make(F2,np.r_[np.repeat(1.5**-.5,4),1.,1.],(1.,1.,2.)); ks=(0,.3,1.,1.5,3**.5,2.,3.,5.); print('5. S2xS2xT2, equal fluxes: field equations to %.0e'%sy.err)
    for l in [(0,0),(1,0),(1,1),(2,0),(2,1)]: print('  ',l,'lowest at torus momentum',np.round(ks,3).tolist(),':',[round(low(sy,rep(l,8),F2,k),4) for k in ks])
    for x in (.95,.7,.3):
        w=np.array([1.,x,np.sqrt(2*(1+x*x))]); Rr=np.array([2*w[1]**2+2*w[2]**2-1,2+2*w[2]**2-x*x])/6; sy=make(F2,np.r_[np.repeat(1/np.sqrt(Rr),2),1.,1.],w); assert sy.err<1e-9; print('   unequal fluxes w2/w1=',x,'uniform mode',round(low(sy,rep((0,0),8),F2),4))
