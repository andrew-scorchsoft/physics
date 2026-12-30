"""Referee's own rebuild of bimetric MM->MM tree amplitudes. Differs from bigamp.py in every step:
sqrt(g)R from the full Ricci tensor (second derivatives kept), e_n(sqrt(g^-1 f)) from det(1-z^2 X)=det(1-zS)det(1+zS) without any matrix root,
and NO gauge fixing (the singular 20x20 Hessian is solved with a constraint; sources are checked to be conserved). m=1, 1/Mg^2=x, 1/Mf^2=1-x, mostly-plus metric."""
import os;os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
eta=np.diag([-1.,1,1,1]);I4=np.eye(4)
def mul(sub,A,B):
    i,o=sub.split('->');a,b=i.split(',');s=f'...{a},...{b}->...{o}';R={}
    for p,x in A.items():
        for q,y in B.items():
            if not p&q: v=np.einsum(s,x,y);R[p|q]=R[p|q]+v if p|q in R else v
    return R
def add(*T):
    R={}
    for c,A in T:
        for p,x in A.items(): R[p]=R[p]+c*x if p in R else c*x
    return R
ap=lambda s,A:{p:np.einsum(s,x) for p,x in A.items()}
m=lambda a,b:mul(',->',a,b)
one={0:np.ones(())}
def e_of(X):
    """e_1..e_4 of a matrix by minors (Faddeev-LeVerrier)"""
    M={0:I4+0j};out=[]
    for k in range(1,5):
        AM=mul('ab,bc->ac',X,M);c=ap('...aa->...',AM);c=add((1/k,c));out.append(c)
        M=add((-1,AM),(1,{p:np.asarray(v)[...,None,None]*I4 for p,v in c.items()}))
    return out
def series(A,co):
    """sum co[k] N^k, N nilpotent part of scalar A"""
    N={p:v for p,v in A.items() if p};P=one;R=add((co[0],one))
    for c in co[1:]: P=m(P,N);R=add((1,R),(c,P))
    return R
def geom(H,n):
    g=add((1,{0:eta+0j}),(1,H));N={p:np.einsum('ab,...bc->...ac',eta,v) for p,v in H.items()};inv={0:I4+0j};P=inv
    for k in range(1,n+1): P=mul('ab,bc->ac',P,N);inv=add((1,inv),((-1)**k,P))
    gi={p:np.einsum('...ab,bc->...ac',v,eta) for p,v in inv.items()}
    det=add((1,one),*[(1,c) for c in e_of(N)]);sq=series(det,[1,.5,-1/8,1/16,-5/128]);return g,gi,sq
def EH(H,K,n):
    g,gi,sq=geom(H,n);D=lambda A:{p:1j*np.einsum('...a,...bcd->...abcd' if v.ndim>=3 and A is G else '...a,...bc->...abc',K[p],v) for p,v in A.items() if p}
    G=None;dg=D(H)                                   # d_a g_bc
    Gl=add((.5,ap('...bac->...abc',dg)),(.5,ap('...cab->...abc',dg)),(-.5,dg))   # Gamma_{a bc}
    G=mul('ad,dbc->abc',gi,Gl)
    dG={p:1j*np.einsum('...e,...abc->...eabc',K[p],v) for p,v in G.items()}
    tr=ap('...aab->...b',G)
    Ric=add((1,ap('...aabc->...bc',dG)),(-1,ap('...baac->...bc',dG)),(1,mul('a,abc->bc',tr,G)),(-1,mul('abd,dac->bc',G,G)))
    return m(sq,mul('bc,bc->',gi,Ric)),gi,sq
def sqrt_e(X):
    """e_n(S), S^2=X near 1: solve E1=s1^2-2s2, E2=s2^2-2s1s3+2s4, E3=s3^2-2s2s4, E4=s4^2 by Newton in the nilpotent algebra"""
    E=e_of(X);s=[add((c,one)) for c in(4,6,4,1)];c=(4.,6.,4.,1.)
    J=np.array([[8,-2,0,0],[-2*4,12,-8,2],[0,-2,8,-12],[0,0,0,2.]]);Ji=np.linalg.inv(J)
    for _ in range(6):
        F=[add((1,m(s[0],s[0])),(-2,s[1]),(-1,E[0])),add((1,m(s[1],s[1])),(-2,m(s[0],s[2])),(2,s[3]),(-1,E[1])),
           add((1,m(s[2],s[2])),(-2,m(s[1],s[3])),(-1,E[2])),add((1,m(s[3],s[3])),(-1,E[3]))]
        s=[add((1,s[i]),*[(-Ji[i,j],F[j]) for j in range(4)]) for i in range(4)]
    return s
def L(hs,fs,ks,x,be):
    n=len(hs);full=(1<<n)-1;K={S:sum(ks[i] for i in range(n) if S>>i&1) for S in range(1,1<<n)}
    H={1<<i:h+0j for i,h in enumerate(hs)};F={1<<i:h+0j for i,h in enumerate(fs)}
    a,gi,sq=EH(H,K,n);b,_,_=EH(F,K,n)
    X=mul('ab,bc->ac',gi,add((1,{0:eta+0j}),(1,F)));s=sqrt_e(X)
    V=m(sq,add((be[0],one),*[(be[i+1],s[i]) for i in range(4)]))
    return a[full]/(2*x)+b[full]/(2*(1-x))-V[full]
def betas(b1,b2,b3): return [-(3*b1+3*b2+b3),b1,b2,b3,-(b1+3*b2+3*b3)]   # flat vacuum
B=[]
for a in range(4):
    for b in range(a,4): e=np.zeros((4,4));e[a,b]=e[b,a]=1 if a==b else .5**.5;B.append(e)
B=np.array(B);BG=np.concatenate([B,0*B]);BF=np.concatenate([0*B,B])
def hess(q,x,be): return L([BG[:,None],BG[None]],[BF[:,None],BF[None]],[q,-q],x,be)*np.ones((20,20))
def pols(E,p,th):
    """rest-frame spin-1 vectors boosted along z then rotated by th about y; index up"""
    c,s=np.cos(th),np.sin(th);v={1:np.array([0,-c,-1j,s])/2**.5,-1:np.array([0,c,-1j,-s])/2**.5,0:np.array([p,E*s,0,E*c])+0j}
    o=lambda a,b:np.outer(v[a],v[b])
    T={2:o(1,1),1:(o(1,0)+o(0,1))/2**.5,0:(o(1,-1)+o(-1,1)+2*o(0,0))/6**.5,-1:(o(-1,0)+o(0,-1))/2**.5,-2:o(-1,-1)}
    return {l:eta@t@eta for l,t in T.items()},eta@np.array([E,p*s,0,p*c])
WARD=[0.]   # largest violation of the Ward identity seen
def amp(s,t,x,b1,b2,b3,hel):
    be=np.array(betas(b1,b2,b3),float);E=s**.5/2;p=(s/4-1)**.5;th=np.arccos(1+2*t/(s-4))
    st=[pols(E,p,0),pols(E,p,np.pi),pols(E,p,th),pols(E,p,th+np.pi)]
    # massive mode orthogonal to the massless one: h=x*phi, l=-(1-x)*phi
    q0=np.array([-1.7,0,0,0]);T=pols(1.,0.,0)[0][2];f=lambda w:L([x*T,x*T.conj()],[-(1-x)*T,-(1-x)*T.conj()],[w*q0,-w*q0],x,be).real
    m0=f(0.);k2=(f(1.)-m0)/1.7**2;mu=-k2/m0;be=be*mu;Z=k2**-.5   # L2=k2(w^2-1) for a pair of legs -> canonical when k2 Z^2=1
    out=[]
    for h in hel:
        e=[st[0][0][h[0]],st[1][0][h[1]],st[2][0][h[2]].conj(),st[3][0][h[3]].conj()];k=[st[0][1],st[1][1],-st[2][1],-st[3][1]]
        hs=[Z*x*y for y in e];fs=[-Z*(1-x)*y for y in e];M=L(hs,fs,k,x,be)
        for i,j,u,v in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
            Q=k[i]+k[j];A=lambda a,b,w:L([hs[a],hs[b],BG],[fs[a],fs[b],BF],[k[a],k[b],w],x,be)
            J1,J2=A(i,j,-Q),A(u,v,Q);H=hess(Q,x,be);H=(H+H.T)/2
            G=np.array([np.outer(Q,I4[c])+np.outer(I4[c],Q) for c in range(4)]);N=np.einsum('iab,cab->ic',np.concatenate([B,B]),G);N=N/np.linalg.norm(N)
            WARD[0]=max(WARD[0],abs(H@N).max()/abs(H).max(),abs(J2@N).max()/abs(J2).max())   # diagonal diffeos: null and conserved, so gauge independent
            KK=np.block([[H,N*abs(H).max()],[N.T*abs(H).max(),np.zeros((4,4))]]);y=np.linalg.solve(KK,np.concatenate([J2,np.zeros(4)]))[:20]
            M=M-J1@y
        out.append(M)
    return np.array(out),mu,Z
if __name__=="__main__":
    import time,bigamp as A;t0=time.time();hel=[(0,0,0,0),(1,0,1,0),(1,1,1,1),(1,-1,1,-1),(2,1,2,1),(2,2,2,2),(1,0,0,0),(2,0,1,-1),(1,-1,0,0)]
    w=0
    for s,t,x,b1,b2,b3 in((11.3,-1.7,.5,.4,.1,.4),(37.,-9.2,.3,.9,-.2,.5),(400.,-60.,.5,.3,.2,.3)):
        n=b1+2*b2+b3;mine,mu,Z=amp(s,t,x,b1,b2,b3,hel);his=A.amps([s],t,x,b2/n,b3/n,hel)[:,0]
        print("s,t,x,b1,b2,b3=",s,t,x,b1,b2,b3)
        for h,a,b in zip(hel,mine,his): print("  ",h,"mine %+.10f%+.1ej   bigamp %+.10f"%(a.real,a.imag,b.real));w=max(w,abs(abs(a)-abs(b))/abs(b) if abs(b)>1e-9 else abs(a))
    print("worst relative |mine|-|bigamp|: %.1e"%w,"Ward %.1e"%WARD[0],"%.0fs"%(time.time()-t0))
