"""Independent check A: tree-level 2->2 amplitudes of the massive mode of
Hassan-Rosen bimetric theory, from the action itself, at fixed t and large s.

Nothing is copied from any paper's amplitude.  Fields are sums of plane waves
with nilpotent labels, so the multilinear part of the action is read off exactly.
S = M^2/2 [sqrt(-g)R(g) + r sqrt(-f)R(f)] - c sqrt(-g) sum b_n e_n(sqrt(g^-1 f)).
All 625 transversity amplitudes.  -+++ signature, all momenta incoming inside.
usage: refA_bigravity.py [b2 [b3 [r]]]   (b1=1; b0,b4 fixed by flat space)
"""
import sys, numpy as np, itertools
R=np.longdouble; C=np.clongdouble
eta=np.diag([-1,1,1,1]).astype(R)
SUB=[[T for T in range(16) if T&S==T] for S in range(16)]
def mm(A,B):                       # product of matrix-valued elements
    out=np.zeros(np.broadcast_shapes(A.shape,B.shape),C)
    nzA=[bool(np.any(A[S])) for S in range(16)]; nzB=[bool(np.any(B[S])) for S in range(16)]
    for S in range(16):
        for T in SUB[S]:
            if nzA[T] and nzB[S^T]:
                out[S]+=np.einsum('...ij,...jk->...ik',A[T],B[S^T])
    return out
def ein(sub,A,B):
    a,b=sub.split('->')[0].split(','); o=sub.split('->')[1]
    res=None
    for S in range(16):
        for T in SUB[S]:
            if np.any(A[T]) and np.any(B[S^T]):
                x=np.einsum(f'...{a},...{b}->...{o}',A[T],B[S^T])
                if res is None: res=np.zeros((16,)+x.shape,C)
                res[S]+=x
    if res is None:
        x=np.einsum(f'...{a},...{b}->...{o}',A[0],B[0]); res=np.zeros((16,)+x.shape,C)
    return res
def one(n,shape):
    o=np.zeros((16,)+shape+(n,n),C); o[0]=np.eye(n); return o
def series(D,co):
    out=co[0]*one(4,D.shape[1:-2]); P=None
    for c in co[1:]:
        P=D if P is None else mm(P,D); out=out+c*P
    return out
def tr(A): return np.einsum('...ii->...',A)[...,None,None]
def sm(a,b): return mm(a,b)      # scalars kept as 1x1 matrices
def esym(X):
    p1=tr(X);X2=mm(X,X);p2=tr(X2);X3=mm(X2,X);p3=tr(X3);p4=tr(mm(X2,X2))
    e0=np.zeros_like(p1);e0[0]=1;e1=p1
    e2=(sm(e1,p1)-p2)/2; e3=(sm(e2,p1)-sm(e1,p2)+p3)/3
    e4=(sm(e3,p1)-sm(e2,p2)+sm(e1,p3)-p4)/4
    return [e0,e1,e2,e3,e4]
INV=[1,-1,1,-1,1]; SQ=[R(1),R(1)/2,-R(1)/8,R(1)/16,-R(5)/128]
def sqrtdet(a):                    # sqrt(-det(eta+a)); = det of matrix sqrt
    return esym(series(np.einsum('ij,...jk->...ik',eta,a),SQ))[4]
def EH(a,mom):
    """sqrt(-g) g^mn(G G - G G), equal to sqrt(-g)R up to a divergence"""
    gi=mm(series(np.einsum('ij,...jk->...ik',eta,a),INV),one(4,a.shape[1:-2])*1)
    gi=np.einsum('...ij,jk->...ik',gi,eta)
    d=np.stack([1j*mom[S][:,None,None]*a[S][...,None,:,:] for S in range(16)]) # d_k g_ij
    low=(np.einsum('...kij->...ijk',d)+np.einsum('...jik->...ijk',d)-np.einsum('...ijk->...ijk',d))/2
    # low_{i jk} = (d_k g_ij + d_j g_ik - d_i g_jk)/2
    G=ein('ai,ijk->ajk',gi,low)
    t=np.einsum('...aab->...b',G)
    Q=ein('amb,bna->mn',G,G)-ein('amn,a->mn',G,t)
    return sm(tr(mm(gi,np.swapaxes(Q,-1,-2))),sqrtdet(a))[...,0,0]
def pot(a,b,be):
    gi=series(np.einsum('ij,...jk->...ik',eta,a),INV)
    D=mm(gi,np.einsum('ij,...jk->...ik',eta,b)+one(4,b.shape[1:-2])); D=D-one(4,D.shape[1:-2])
    X=series(D,SQ); e=esym(X)
    return sm(sqrtdet(a),sum(be[n]*e[n] for n in range(5)))[...,0,0]
class Theory:
    def __init__(s,b2=0.,b3=1.,r=1.,c=1.):
        b1=R(1);b2=R(b2);b3=R(b3)
        s.be=[-(3*b1+3*b2+b3),b1,b2,b3,-(b1+3*b2+3*b3)]; s.r=R(r); s.c=R(c)
        s.norm()
    def L(s,G,H,mom):
        """a = G + H, b = G - H/r  (kinetic-diagonal), M^2=2"""
        a=G+H;b=G-H/s.r
        return EH(a,mom)+s.r*EH(b,mom)-s.c*pot(a,b,s.be)
    def norm(s):
        def q(kind,p2):
            k=np.sqrt(R(max(p2,0))+R(4)); w=np.sqrt(k*k-R(p2)); p=np.array([w,0,0,k],R)
            e=np.zeros((4,4),C); e[1,2]=e[2,1]=1/np.sqrt(R(2))
            F=np.zeros((16,4,4),C); F[1]=e;F[2]=e; mom=np.zeros((16,4),R); mom[1]=[-p[0],*p[1:]];mom[2]=-mom[1]
            Z=np.zeros_like(F)
            return (s.L(F,Z,mom) if kind=='G' else s.L(Z,F,mom))[3].real
        # q = N(-p^2 - m^2)
        s.NG=(q('G',0)-q('G',1)); s.NH=(q('H',0)-q('H',1)); s.m2=-q('H',0)/s.NH
        s.mG2=-q('G',0)/s.NG
    def verts(s,pols,ps):
        pass
def pol(E,p,th,m,basis='T'):
    c,sn=np.cos(th),np.sin(th)
    if basis=='T':
        v={+1:1j/(np.sqrt(R(2))*m)*np.array([p,E*sn+1j*m*c,0,E*c-1j*m*sn],C),
           -1:1j/(np.sqrt(R(2))*m)*np.array([p,E*sn-1j*m*c,0,E*c+1j*m*sn],C),
            0:np.array([0,0,1,0],C)}
    else:
        v={+1:np.array([0,c,1j,-sn],C)/np.sqrt(R(2)),-1:np.array([0,c,-1j,-sn],C)/np.sqrt(R(2)),
            0:np.array([p,E*sn,0,E*c],C)/m}
    o=np.outer
    T=[o(v[-1],v[-1]),(o(v[-1],v[0])+o(v[0],v[-1]))/np.sqrt(R(2)),
       (o(v[1],v[-1])+o(v[-1],v[1])+2*o(v[0],v[0])*(1 if basis=='T' else 1))/np.sqrt(R(6)),
       (o(v[1],v[0])+o(v[0],v[1]))/np.sqrt(R(2)),o(v[1],v[1])]
    if basis!='T':   # spin-2 zero mode from e+ e- signs of this phase choice
        T[2]=(-(o(v[1],v[-1])+o(v[-1],v[1]))*(-1)*(-1)+2*o(v[0],v[0]))/np.sqrt(R(6))
    return T
SYM=[(i,j) for i in range(4) for j in range(i,4)]
def basisT():
    B=np.zeros((10,4,4),C)
    for n,(i,j) in enumerate(SYM): B[n,i,j]=B[n,j,i]=1
    return B
def amplitude(th_,s_,t_,basis='T',check=False,crossed=False):
    """returns array [5,5,5,5] over tau1..tau4 = -2..2, unit-normalised states"""
    m=np.sqrt(th_.m2); s_=R(s_)*th_.m2; t_=R(t_)*th_.m2
    E=np.sqrt(s_)/2; p=np.sqrt(E*E-th_.m2); th=np.arccos(1+t_/(2*p*p)); pi=R(np.pi) if False else np.arccos(R(-1))
    angs=[R(0),pi,th,th-pi]
    P=np.array([[E,p*np.sin(a),0,p*np.cos(a)] for a in angs],R); P[2:]*=-1
    eps=[np.array(pol(E,p,a,m,basis)) for a in angs]          # upper index
    low=lambda e: np.einsum('ij,...jk,kl->...il',eta,e,eta)
    Pl=P*np.array([-1,1,1,1],R)
    nrm=1/np.sqrt(th_.NH)
    # off-shell currents
    B=low(basisT())
    def J(i,j,kind):
        mom=np.zeros((16,4),R)
        k=[Pl[i],Pl[j],-(Pl[i]+Pl[j])]
        for S in range(8): mom[S]=sum(k[n] for n in range(3) if S>>n&1) if S else 0
        F=np.zeros((16,5,5,10,4,4),C);X=np.zeros_like(F)
        F[1]=low(eps[i])[:,None,None]*nrm; F[2]=low(eps[j])[None,:,None]*nrm; X[4]=B[None,None]
        return th_.L(X,F,mom)[7] if kind=='G' else th_.L(np.zeros_like(F),F+X,mom)[7]
    def up(j): # coefficients J_n = J^{mu nu} B_n,{mu nu}; rebuild J with both lower via metric duality
        T=np.zeros(j.shape[:2]+(4,4),C)
        for n,(a,b) in enumerate(SYM):
            v=j[...,n]*eta[a,a]*eta[b,b]; T[...,a,b]=v/(1 if a==b else 2);T[...,b,a]=T[...,a,b]
        return T   # J^{mu nu}: B_n lowered, so sum J^{ab} (lowB_n)_{ab}=j_n
    A=np.zeros((5,)*4,C)
    for (i,j,k,l,o) in [(0,1,2,3,'abx,cdx->abcd'),(0,2,1,3,'acx,bdx->abcd'),(0,3,1,2,'adx,bcx->abcd')]:
        q=P[i]+P[j]; ql=Pl[i]+Pl[j]; q2=q@ql
        for kind in 'GH':
            T1,T2=up(J(i,j,kind)),up(J(k,l,kind))
            if kind=='G':
                if check: print('  conservation',np.max(abs(T1@ql)),'of',np.max(abs(T1)))
                M=eta;cf=R(1);den=th_.NG*q2
            else:
                M=eta+np.outer(ql,ql)/th_.m2;cf=R(2)/3;den=th_.NH*(q2+th_.m2)
            T1M=np.einsum('ij,...jk,kl->...il',M,T1,M); tr1=np.einsum('...ij,ij->...',T1,M);tr2=np.einsum('...ij,ij->...',T2,M)
            f=lambda T:T.reshape(5,5,16)
            A+=(np.einsum(o,f(T1M),f(T2))-cf/2*np.einsum(o.replace('x',''),tr1,tr2))/den
    mom=np.zeros((16,4),R)
    for S in range(1,16): mom[S]=sum(Pl[n] for n in range(4) if S>>n&1)
    mom[15]=0
    F=np.zeros((16,5,5,5,5,4,4),C)
    for n in range(4):
        sh=[1]*4;sh[n]=5; F[1<<n]=(low(eps[n])*nrm).reshape(sh+[4,4])
    A+=th_.L(np.zeros_like(F),F,mom)[15]
    return A
if __name__=='__main__':
    a=[float(x) for x in sys.argv[1:]]
    T=Theory(*a)
    print('beta =',[float(x) for x in T.be],' N_G,N_H,m^2,m_G^2 =',*[f'{float(x):.6g}' for x in (T.NG,T.NH,T.m2,T.mG2)])
    amplitude(T,30,-0.7,check=True)
    ss=[400.,1600.,6400.]
    for basis in 'TH':
      for t in (-0.7,-2.3):
        X=[amplitude(T,x,t,basis) for x in ss]
        mx=[np.max(abs(x)) for x in X]
        k=np.unravel_index(np.argmax(abs(X[-1])),X[-1].shape)
        print(basis,'t=',t,'max|A|:',*[f'{float(x):.4e}' for x in mx],' local powers:',
          *[f'{float(np.log(mx[i+1]/mx[i])/np.log(R(4))):.4f}' for i in range(2)],' worst',tuple(int(q)-2 for q in k))
        sup=[np.max(abs(x))/y**2 for x,y in zip(X,ss)]; print('    max|A|/s^2:',*[f'{float(x):.5f}' for x in sup])
