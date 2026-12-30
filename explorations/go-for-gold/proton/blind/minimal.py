# numeric infeasibility: minimise sum of |ampl|^2 over flavour matrices for every channel subset
import numpy as np, itertools, sys
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
from scipy.optimize import least_squares
from hide import V,W
names=['Pe','Pmu','Se','Smu','Npi','K+','K0']
V_=jnp.array(V)
def uni(x):
    A=(x[:9]+1j*x[9:18]).reshape(3,3);Q,R=jnp.linalg.qr(A);return Q
H=lambda A,B:A.conj().T@B
def res(x,a,b,mask):
    UC,DC,EC,E=[uni(x[18*i:18*i+18]) for i in range(4)]; ph=jnp.exp(1j*x[72:77]);D=jnp.diag(ph[:3])@V_@jnp.diag(jnp.array([ph[3],ph[4],1.]));U=jnp.eye(3)
    ce=a*H(UC,U)[0,0]*H(DC,E)+b*jnp.outer(H(DC,U)[:,0],H(UC,E)[0]);cec=a*(H(UC,U)[0,0]*H(EC,D)+jnp.outer(H(EC,U)[:,0],H(UC,D)[0]))
    cn=lambda al,be:a*H(UC,D)[0,al]*DC[:,be].conj()+b*H(DC,D)[be,al]*UC[:,0].conj()
    g=[W['pi']*jnp.array([ce[0,0],cec[0,0],0]),W['pi']*jnp.array([ce[0,1],cec[1,0],0]),W['K0']*jnp.array([ce[1,0],cec[0,1],0]),W['K0']*jnp.array([ce[1,1],cec[1,1],0]),
       W['pip']*cn(0,0),W['us_d']*cn(0,1)+W['ud_s']*cn(1,0),W['ds_u']*cn(0,1)-W['ud_s']*cn(1,0)]
    v=(jnp.stack(g)*mask[:,None]).ravel()/(a+b);return jnp.concatenate([v.real,v.imag])
f=jax.jit(res);J=jax.jit(jax.jacfwd(res))
rng=np.random.default_rng(3)
def best(a,b,S,n=12):
    m=np.array([1. if i in S else 0. for i in range(7)]);bst=9
    for _ in range(n):
        s=least_squares(lambda x:np.asarray(f(x,a,b,m)),rng.normal(size=77),jac=lambda x:np.asarray(J(x,a,b,m)),method='trf',max_nfev=150,xtol=1e-15,ftol=1e-15,gtol=1e-15)
        bst=min(bst,np.sqrt(2*s.cost))
        if bst<1e-10:break
    return bst
for lab,a,b in (('SU5',1.,0.),('SO10 r=1',1.,1.),('flipped',0.,1.),('SO10 r=60',60.,1.)):
    print('==',lab,'ALL7',best(a,b,range(7)))
    for drop in range(7):
        S=[i for i in range(7) if i!=drop];print('  drop %-4s min=%.2e'%(names[drop],best(a,b,S)))
    for S in ([0,1,2,3,5],[0,1,2,3,6],[0,1,2,3,5,6],[0,1,2,3,4],[4,5,6],[0,1,2,3]):print('  only',[names[i] for i in S],'%.2e'%best(a,b,S))
    sys.stdout.flush()
