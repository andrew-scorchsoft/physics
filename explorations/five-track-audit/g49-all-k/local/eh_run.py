from eh_limit import *
from scipy.linalg import null_space
def config(x,zeta,rot=np.eye(2),gaugeU=np.eye(2)):
    N,I,ev=slice_pt(x,zeta)
    H=(N+N.conj().T)/2; K=(N-N.conj().T)/2j
    a=[np.zeros((2,2),complex) for _ in range(4)]
    a[1]=H; a[2]=-K
    # SU(2)_L: a_{al ad} -> rot a ; a_mu = tr(sigmabar_mu a_mat)/2
    am=np.einsum('mab,mij->abij',np.array(sig),np.array(a))
    am=np.einsum('ab,bcij->acij',rot,am)
    sb=[s0]+[-1j*t for t in tau]
    a=[0.5*np.einsum('ba,abij->ij',sb[m],am) for m in range(4)]
    w=np.zeros((2,2),complex); w[0]=I
    a=[gaugeU@q@gaugeU.conj().T for q in a]; w=np.einsum('ij,aj->ai',gaugeU,w)
    return a,w
def su2(axis,th): return np.cos(th/2)*s0+1j*np.sin(th/2)*tau[axis]
def density(x,zeta,z,s=(1j,1j,-1),rot=np.eye(2),gu=np.eye(2),info=False):
    a,w=config(x,zeta,rot,gu); v0=pack(a,w)
    m=moment(a,w)
    err=max(abs(m[0]).max(),abs(m[1]).max(),abs(m[2]-zeta*np.eye(2)).max())
    # gauge directions and G
    V=np.array([gauge(a,w,t) for t in range(4)]); G=V@V.T
    Ginv=np.linalg.inv(G)
    # tangent vectors to moduli: d/dx and SU(2)_L generators
    h=1e-5
    def cen(f): return (8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)
    tv=[cen(lambda e:pack(*config(x+e,zeta,rot,gu)))]+[cen(lambda e:pack(*config(x,zeta,su2(ax,e)@rot,gu))) for ax in range(3)]
    tv=np.array(tv); hor=tv-(tv@V.T)@Ginv@V
    g=hor@hor.T
    vol=np.sqrt(abs(np.linalg.det(g)))
    # fermions
    L=L_matrix(a,w,s); LL=L@L.conj().T
    llerr=abs(LL-np.kron(np.eye(2),G)).max()
    ker=null_space(L,rcond=1e-9)
    M=np.hstack([L.conj().T@np.linalg.inv(LL),ker])
    jac=1/np.linalg.det(M)**4/np.linalg.det(G)**4   # det G^{-1-3} from coarea/orbit and chi
    kk=np.array([ker.T@K@ker for K in kforms(z)])
    b=berezin(kk,Ginv)*jac
    if info: return err,llerr,ker.shape,b,g,G
    return vol*b
if __name__=="__main__":
    for x in (.3,1.1):
        for z in (1,-1):
            e=density(x,1.,z,info=True); print(x,z,'momerr %.1e LLerr %.1e'%e[:2],e[2],'berezin',e[3])
    R=su2(0,.7)@su2(1,1.3)@su2(2,.4); U=su2(1,.9)@su2(2,2.)*np.exp(.3j)
    print('rot/gauge invariance',density(.6,1.,1),density(.6,1.,1,rot=R),density(.6,1.,1,gu=U))
    so3=8*np.pi**2
    for z in (1,-1,1j,-1j,0):
        f=lambda x:density(x,1.,z).real
        I,er=quad(f,2e-4,60,limit=200,epsabs=1e-9,epsrel=1e-8,points=[.5,1,3])
        print('z=',z,'X2=',I*so3/(16*np.pi**2),'+-',er*so3/16/np.pi**2,'imag@1',density(1.,1.,z).imag)
    f=lambda x:density(x,3.7,1).real
    I,er=quad(f,2e-4*1.9,115,limit=200,epsabs=1e-9,epsrel=1e-8,points=[1,2,6]); print('zeta=3.7 z=1 X2=',I*so3/16/np.pi**2)
