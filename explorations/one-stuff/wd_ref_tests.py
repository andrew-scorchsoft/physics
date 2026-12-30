"""Referee check 2. My own test theories, full tensor kernels W=1/2 T_ij K_ijkl T_kl, with
T_0i, T_00 fixed by conservation. Units: G_N=1, GR's massless pole at c=1, common factor dropped."""
import numpy as np
rng=np.random.default_rng(1)
def sym(): a=rng.normal(size=(3,3)); return a+a.T
def parts(T,k,w):
    g=T@k/w; rho=k@g/w; return rho,g,np.trace(T)
def gr(T,k,w):
    r,g,tr=parts(T,k,w); k2=k@k
    return ((T*T).sum()-2*g@g+r*r-0.5*(tr-r)**2)/(k2-w*w)
def tensor_field(T,k,w,lam,c1sq,b):
    """add q_ij: L=1/2 qdot^2-1/2 c1sq (d q)^2-1/2 b (d_i q_ij)^2+lam q_ij T_ij; healthy if b>-c1sq.
    Solve the 9x9 mode equation; gauge-free, no constraint."""
    I=np.eye(3); k2=k@k
    P=np.einsum('ik,jl->ijkl',I,I); S=.5*(P+P.transpose(0,1,3,2))
    kk=np.outer(k,k); B=np.einsum('jl,ik->ijkl',kk,I); B=.25*(B+B.transpose(1,0,2,3)+B.transpose(0,1,3,2)+B.transpose(1,0,3,2))
    M=((c1sq*k2-w*w)*P+b*B).reshape(9,9)
    return lam**2*T.reshape(9)@np.linalg.solve(M,T.reshape(9))
def vec_field(T,k,w,lam,c2):              # healthy vector coupled to T_0i
    _,g,_=parts(T,k,w); return lam**2*g@g/(c2*k@k-w*w)
def vec_constraint(T,k,w,lam):            # no time kinetic term, L=+1/2(dA)^2_T : no wave, instantaneous
    _,g,_=parts(T,k,w); k2=k@k; gt=g-k*(k@g)/k2; return -lam**2*gt@gt/k2
def F(K,n):                               # read off F2,F1 at n=w/k
    k=np.array([0,0,1.]); s=np.zeros((3,3)); s[0,0]=1; s[1,1]=-1; v=np.zeros((3,3)); v[0,2]=v[2,0]=1
    F2=K(s,k,n)/2; g2=1/n**2; return F2,K(v,k,n)/g2
def smooth(K):                            # direction dependence as k->0 at fixed w=i (upper half plane)
    T=sym(); out=[]
    for eps in(1e-1,1e-2,1e-3):
        vals=[K(T,eps*u/np.linalg.norm(u),1j) for u in rng.normal(size=(6,3))]; out.append(np.ptp(np.real(vals)))
    return out
def report(name,K,PT,cT):
    mu=-F(K,1e-5)[1]/2; n=1e4; Z=n**2*-F(K,n)[0]; Z1=-F(K,n)[1]/2
    print(f"{name:34s} mu={mu:.4f} Z2={Z:.4f} Z1={Z1:.4f} P_T={PT:.4f} floor={mu/cT**3:.4f}",
          'HOLDS' if PT>=mu/cT**3-1e-6 else 'FAILS','| spread at k->0:',['%.1e'%s for s in smooth(K)])
report('Einstein',gr,1,1)
l=.6
for c1sq,b in((1.4,.5),(.5,-.3),(2.,3.)):
    c=np.sqrt(c1sq); report(f'+tensor q_ij c1^2={c1sq} b={b}',lambda T,k,w:gr(T,k,w)+tensor_field(T,k,w,l,c1sq,b),1+l*l/c**3,max(1,c))
for c2 in(.5,3.):
    report(f'+vector on T_0i, c^2={c2}',lambda T,k,w:gr(T,k,w)+vec_field(T,k,w,l,c2),1,1)
report('+instantaneous vector constraint',lambda T,k,w:gr(T,k,w)+vec_constraint(T,k,w,l),1,1)
# slow vector: dragging read at n above the wave speed (assumption 5 broken)
K=lambda T,k,w:gr(T,k,w)+vec_field(T,k,w,l,1e-8)
print('slow vector c=1e-4, drag at n=1e-3: mu=',-F(K,1e-3)[1]/2,'> P_T=1 : FAILS')
# second tensor field that hears matter stress but not the orbit's field stress (assumption 4 broken)
ph=np.linspace(0,2*np.pi,400,endpoint=False); x=np.array([np.cos(ph),np.sin(ph)]); v=np.array([-np.sin(ph),np.cos(ph)])
tf=lambda A:A-.5*np.einsum('ii...->...',A)*np.eye(2)[:,:,None]
osc=lambda A:A-A.mean(-1,keepdims=True)
m=osc(np.einsum('i...,j...->ij...',v,v)); tot=osc(np.einsum('i...,j...->ij...',v,v)-np.einsum('i...,j...->ij...',x,x))
print('matter-only stress power / total-stress power, circular orbit =',(m**2).sum()/(tot**2).sum())
# Scalar charges: P_T/P_E at fixed I_ij(t), and at fixed masses+period (Kepler with G_AB)
for a0,aA,aB in((.3,.3,.3),(.3,0,0),(.05,-.5,.5),(.05,.5,.5)):
    GN=1+a0**2; mu=1/GN; GAB=1+aA*aB
    print(f'scalar a0={a0} aA={aA} aB={aB}: mu={mu:.4f} same I_ij(t): {1/GN:.4f}  same masses+period: {(1/GN)*(GAB/GN)**(4/3):.4f}')
