# 10+126bar+120 SO(10) Yukawas (type I + II seesaw): fit masses/mixings while suppressing all proton two-body amplitudes
import numpy as np,sys,time
import jax,jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
from scipy.optimize import least_squares
from hide import V,W
mu=np.array([.48e-3,.235,74.]);md=np.array([1.14e-3,.022,1.0]);me=np.array([.469e-3,.099,1.684]) # GeV at MGUT (non-SUSY, typical)
ALL=True;seed=int(sys.argv[1]);T0=time.time();Tmax=float(sys.argv[2]);sym=len(sys.argv)>3
rng=np.random.default_rng(seed)
H_=lambda A,B:A.conj().T@B
def svdord(M):  # M = conj(FC) diag F^+
    L,s,Rh=jnp.linalg.svd(M);o=jnp.array([2,1,0]);return L.conj()[:,o],s[o],Rh.conj().T[:,o]
def build(x):
    c=lambda i:x[i]+1j*x[i+1]
    h=jnp.diag(x[0:3]);f=jnp.array([[c(3),c(5),c(7)],[c(5),c(9),c(11)],[c(7),c(11),c(13)]])
    z=jnp.zeros(());g=jnp.array([[z,c(15),c(17)],[-c(15),z,c(19)],[-c(17),-c(19),z]])*(0. if sym else 1.)
    r=74*c(21);s=c(23);tu=c(25);tl=c(27);tD=c(29);kap=c(31)
    Md=h+f+g;Mu=r*(h+s*f+tu*g);Me=h-3*f+tl*g;MD=r*(h-3*s*f+tD*g)/74
    Mn=-MD.T@jnp.linalg.solve(f,MD)+kap*f
    return Mu,Md,Me,Mn
def obs(x):
    Mu,Md,Me,Mn=build(x)
    UC,su,U=svdord(Mu);DC,sd,D=svdord(Md);EC,se,E=svdord(Me)
    _,sn,N=svdord(Mn)
    return UC,su,U,DC,sd,D,EC,se,E,sn,N
def phys(x):
    UC,su,U,DC,sd,D,EC,se,E,sn,N=obs(x)
    K=H_(U,D);P=jnp.abs(H_(E,N))**2
    J=jnp.imag(K[0,1]*K[1,2]*K[0,2].conj()*K[1,1].conj())
    s13=P[0,2];s12=P[0,1]/(1-s13);s23=P[1,2]/(1-s13);R=(sn[1]**2-sn[0]**2)/(sn[2]**2-sn[0]**2)
    return jnp.concatenate([jnp.log(su/mu)/.1,jnp.log(sd/md)/.1,jnp.log(se/me)/.03,
      jnp.array([(jnp.abs(K[0,1])/.225-1)/.01,(jnp.abs(K[1,2])/.0418-1)/.03,(jnp.abs(K[0,2])/.00373-1)/.05,(J/3.1e-5-1)/.1,
                 (s13/.0222-1)/.05,(s12/.307-1)/.06,(s23/.5-1)/.12,(R/.0297-1)/.06])])
def amp(x,lr):
    UC,su,U,DC,sd,D,EC,se,E,sn,N=obs(x);a=1/(1+jnp.exp(-lr));b=1-a
    ce=a*H_(UC,U)[0,0]*H_(DC,E)+b*jnp.outer(H_(DC,U)[:,0],H_(UC,E)[0]);cec=a*(H_(UC,U)[0,0]*H_(EC,D)+jnp.outer(H_(EC,U)[:,0],H_(UC,D)[0]))
    cn=lambda al,be:a*H_(UC,D)[0,al]*DC[:,be].conj()+b*H_(DC,D)[be,al]*UC[:,0].conj()
    v=jnp.concatenate([W['pi']*jnp.concatenate([ce[0,:2],cec[:2,0]]),W['K0']*jnp.concatenate([ce[1,:2],cec[:2,1]]),W['pip']*cn(0,0),W['us_d']*cn(0,1)+W['ud_s']*cn(1,0)])
    nk=W["ds_u"]*cn(0,1)-W["ud_s"]*cn(1,0);v=jnp.concatenate([v,nk]) if ALL else v
    return jnp.concatenate([v.real,v.imag]),jnp.sqrt(jnp.sum(jnp.abs(W['ds_u']*cn(0,1)-W['ud_s']*cn(1,0))**2))
def res(p,lam):
    return jnp.concatenate([phys(p[:33]),lam*amp(p[:33],p[33])[0],1e-2*p[33:]])
f=jax.jit(res);J=jax.jit(jax.jacfwd(res));am=jax.jit(amp);ph=jax.jit(phys)
best=(9,9)
while time.time()-T0<Tmax:
    p=np.zeros(34);p[0:3]=[1e-3,.02,.5];p[:3]*=rng.lognormal(0,1,3)
    p[3:15]=rng.normal(size=12)*np.repeat([1e-3,5e-3,2e-2,2e-2,.1,.3],2)
    p[15:21]=rng.normal(size=6)*np.repeat([5e-3,.05,.5],2);p[21:33]=rng.normal(size=12);p[33]=rng.normal()
    try:
        for lam in (0,3,30,100,300,1000,3000):
            s=least_squares(lambda q:np.nan_to_num(np.asarray(f(q,lam)),nan=1e6,posinf=1e6,neginf=-1e6),p,jac=lambda q:np.nan_to_num(np.asarray(J(q,lam)),posinf=0,neginf=0),x_scale='jac',max_nfev=120);p=s.x
            c2=float(np.sum(np.asarray(ph(p[:33]))**2));v,nk=am(p[:33],p[33]);A=float(np.linalg.norm(v))
            if lam==0 and c2>40:break
            if c2<20 and A<best[1]:
                best=(c2,A);np.save('fit%d%s.npy'%(seed,'s' if sym else ''),p);print('seed',seed,'lam',lam,'chi2 %.2f (17 obs) proton ampl %.2e  n>K0nu %.2e MXp/MX %.2f'%(c2,A,float(nk),np.exp(p[33]/2)),flush=True)
            if time.time()-T0>Tmax or c2>60:break
    except Exception as e:pass
print('seed',seed,'best',best)
