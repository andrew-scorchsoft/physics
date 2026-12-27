import numpy as np, itertools
from chk import *
def Psi10(T): 
    p=1
    for k in T: p*=T[k]**2
    return -p/2**12
def side(O,swap):
    # left: eps on B2 (f reflects L), alpha on B1. right: swapped
    eps=np.array([0,0,0,1]); al=np.array([0,0,1,0])
    if swap: eps,al=al,eps
    T=allth(O); X=Xi(T); s=0
    for d in even:
        e=key(d+eps)
        if par(np.array(e))==1: continue
        s+=sig(al,d)*X[key(d)]*T[key(d)]**2*T[e]**2
    if not swap: ks=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1)]
    else: ks=[(0,0,0,0),(0,0,1,0),(0,0,0,1),(0,0,1,1)]
    p=1
    for k in ks: p*=T[k]
    return s*p/Psi10(T)
def lat(O,which,N=7):
    # n_L,n_R integer 2-vectors, congruent mod 2
    n=np.arange(-N,N+1); A,B=np.meshgrid(n,n,indexing='ij'); A=A.ravel();B=B.ravel()
    q=np.exp(.5j*np.pi*(A*A*O[0,0]+2*A*B*O[0,1]+B*B*O[1,1])); qb=q.conj()
    tot=0
    for p1,p2 in itertools.product([0,1],repeat=2):
        m=((A%2)==p1)&((B%2)==p2)
        a,b,Q,Qb=A[m],B[m],q[m],qb[m]
        # phase (-1)^{m^I}, m=(nL+nR)/2 -> i^{nL+nR}
        if which==5:  # g on loop1: (-1)^{m1}; f on loop2: (-1)^{nR2}
            L=(1j**(a%4)*Q).sum(); R=(1j**(a%4)*(-1.)**b*Qb).sum()
        else:         # f on loop2: (-1)^{m2}; g on loop1: (-1)^{nL1}
            L=(1j**(b%4)*(-1.)**a*Q).sum(); R=(1j**(b%4)*Qb).sum()
        tot+=L*R
    return tot
def F(O):
    Y=O.imag; dY=np.linalg.det(Y)
    return dY*side(O,False)*np.conj(side(O,True))*lat(O,5)*lat(O,6)   # detY^3 * detY^-2
if __name__=='__main__':
    O=np.array([[.13+1.1j,.21+.17j],[.21+.17j,-.2+.9j]]); I=np.eye(2); Z=np.zeros((2,2))
    f0=F(O); print('F',f0, 'sides',side(O,False),side(O,True),lat(O,5),lat(O,6))
    def act(A,B,C,D,O): return (A@O+B)@np.linalg.inv(C@O+D)
    E=lambda a,b,c: np.array([[a,b],[b,c]],float)
    for nm,B in (('T11',E(1,0,0)),('T22',E(0,0,1)),('T12',E(0,1,0))): print(nm,F(act(I,B,Z,I,O))/f0)
    for nm,C in (('C11=2',E(2,0,0)),('C22=2',E(0,0,2)),('C12=2',E(0,2,0)),('C11=4',E(4,0,0))): 
        O2=act(I,Z,C,I,O); print(nm,F(O2)/f0)
    U=np.array([[1,2],[0,1.]]); print('GL',F(U@O@U.T)/f0, F(U.T@O@U)/f0)
    s=np.diag([1,-1.]); print('refl',F(s@O@s)/f0)
    P=np.array([[0,1],[1,0.]]); print('swap',F(P@O@P)/f0,'conj?',np.conj(F(P@O@P))/f0)
    U=np.array([[1,1],[0,1.]]); print('not in group (should differ):',F(U@O@U.T)/f0)
