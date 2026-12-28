"""Referee 5. The state constructions, tested on small random webs (D=4 flat, links with strength 1)."""
import numpy as np
from webs import *
rng=np.random.default_rng(7); ev=lambda M:np.linalg.eigvalsh(M)
def pos(M): e,V=np.linalg.eigh(M); return (V*np.clip(e,0,None))@V.conj().T
for trial in range(3):
    p=diamond(8.,rng); N=len(p); D=Delta(p).toarray(); A=1j*D; T=p[:,0]
    print(f"web {trial}: N={N}, links {int(abs(D).sum()/2)}")
    # Proposition 4: a finite list of smooth averages
    r=np.linalg.norm(p-[0,0,0,0],axis=1); F=np.array([np.exp(-((p-c)**2).sum(1)/2)*(r<2.5) for c in ([0,0,0,0],[.8,0,0,0],[-.8,0,.5,0],[0,.8,0,0])]).T
    reg=np.flatnonzero(r<2.5); U,s,_=np.linalg.svd(F,full_matrices=False); U=U[:,s>1e-9]; n=U.shape[1]
    G=np.linalg.qr(np.hstack([U,np.eye(N)[:,reg]]))[0][:,:len(reg)]; G[:,:n]=U; rest=np.setdiff1d(np.arange(N),reg)
    B=np.hstack([G,np.eye(N)[:,rest]]); d=.01; K=B.T@D@B                      # orthonormal here, so easy to go back
    AE=1j*K[:n,:n]; e,V=np.linalg.eigh(AE); RE=((V*abs(e))@V.conj().T).real/2+d*np.eye(n)
    m=N-n; eps=1/(1+np.arange(m))**2*6/np.pi**2; q=np.zeros(m)
    q=.5+(K[:n,n:]**2).sum(0)/(4*d*eps*.99)                                     # cross terms E-g, each sum of eps_j*d*.99 <= d
    KK=K[n:,n:]; ek=.45*eps
    q+=np.array([(KK[:k,k]**2).sum()/(4*ek[k]) for k in range(m)])              # g_j-g_k charged to the later one
    R=np.zeros((N,N)); R[:n,:n]=RE; R[range(n,N),range(n,N)]=q; W=B@(R+.5j*K)@B.T
    print("  Prop 4: least eigenvalue of W (scaled) %.1e, commutator error %.0e, W on E minus target %.0e, W(x,x) from %.2f to %.1e; SJ mean %.2f"%(ev((R+.5j*K)/np.sqrt(np.outer(np.diag(R),np.diag(R)))).min(),abs(W-W.T-A).max(),abs((U.T@W@U).real-RE).max(),W.real.diagonal().min(),W.real.diagonal().max(),abs(ev(A)).sum()/2/N))
    # the same thing with E chosen, and the variance in SJ
    P=pos(A); print("     variance of the 4 averages, SJ: ",np.round([(f@P@f).real for f in F.T],2)," new state:",np.round([(f@W@f).real for f in F.T],2))
    # Theorem 3 state of the de Sitter proof, and the mended one
    L=np.where(T[:,None]>T[None],D,0); a=.5*np.sqrt((L**2).sum(1).mean()); W3=a*np.eye(N)+.5j*D+L@L.T/4/a
    S=(W3+W3.T).real; w,V=np.linalg.eigh(S); h=(V*np.sqrt(w))@V.T; hi=(V/np.sqrt(w))@V.T; J=hi@A@hi; Wm=h@pos(J)@h
    J2=lambda W:(lambda S:(lambda w,V:np.linalg.eigvalsh((V/np.sqrt(w))@V.T@A@(V/np.sqrt(w))@V.T))(*np.linalg.eigh(S)))((W+W.T).real+1e-12*np.eye(N))
    e=ev(J); jj=J2(Wm); 
    print("  mended: least eig %.1e, commutator error %.0e, max of W'(x,x)-W(x,x) %.3f, |J|<=%.4f, eigenvalues of new J off -1,0,1: %.0e"%(ev(Wm).min(),abs(Wm-Wm.T-A).max(),(Wm-W3).real.diagonal().max(),abs(e).max(),np.min([abs(jj-c) for c in(-1,0,1)],axis=0).max()))
    # sub-regions: J compressed to growing sets converges
    o=np.argmin(r); 
    out=[]
    for R0 in (1.5,2.5,3.2,4.): 
        s_=np.flatnonzero(np.abs(p[:,0])+np.linalg.norm(p[:,1:],axis=1)<=R0); H=h[:,s_]; q_,_=np.linalg.qr(H); C=q_.conj().T@J@q_; k=np.flatnonzero(s_==o)[0]; v=q_.conj().T@h[:,o]; out.append((v.conj()@pos(C)@v).real)
    print("     mended W'(o,o) worked out in growing regions:",np.round(out,4)," full:",round(Wm[o,o].real,4))
    # shared past link: bound including the diagonal, and a state with Re W=0 between ANY two different points
    x=np.argmin(T); Aset=np.flatnonzero(D[x]>0); 
    Rg=np.zeros(N)+1.; order=np.argsort(T)                                       # each past point x shares out eps=1/(number of future links)
    fut=(D>0).sum(1)
    for y in range(N): pl=np.flatnonzero(D[:,y]>0); Rg[y]+=(fut[pl]/4.).sum()
    Wd=np.diag(Rg)+.5j*D
    for nm,w_ in (("mended",Wm),("diagonal",Wd)):
        M=w_.real[np.ix_(Aset,Aset)]; nA=len(Aset); print(f"  {nm}: least eig {ev(w_).min():.2f}; |A|={nA}, average of W over pairs {M.mean():.4f} >= bound {1/(4*w_[x,x].real):.4f}; without y=y' {(M.sum()-np.trace(M))/nA/(nA-1):.4f}")
