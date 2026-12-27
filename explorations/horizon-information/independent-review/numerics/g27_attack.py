"""Try to beat rho(d) nonlinearly.  Evolve outward from the tube (g27_nonlinear.tube) with
free tube flux theta(t)=sum c_j phi_j(t); optimise c at fixed absorbed mass M for the
smallest M/I relative to rho(d)=||K_d||^-2 at the d actually realised."""
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
from g27_linear_norm import kernel_table,k2fun,norm
from g27_nonlinear import tube
K2=k2fun(kernel_table(N=200,beta=10.,rtol=1e-9))
ds=np.geomspace(.3,400,60); R=np.array([norm(K2,d,4096)**-2 for d in ds]); rho=lambda d:np.exp(CubicSpline(np.log(ds),np.log(R))(np.log(d)))
J=7
def run(C,M0,V,**k):
    """C (batch,J) shape coefs; amplitude set so tube mass M0 : R'=theta^2 (tube gauge) => int theta^2=2 M0"""
    j=np.arange(1,J+1); 
    basis=np.array([1.]+[0]*0) if 0 else None
    def raw(t): return C@np.r_[1.,np.cos(np.pi*j[:-1]*t)] if 0 else C@np.cos(np.pi*(j-1)*t)
    n=(C**2)@np.r_[1.,.5*np.ones(J-1)]                 # int_0^1 raw^2
    s=np.sqrt(2*M0/(n*V)); r=tube(lambda t:s*raw(t),V,**k); 
    return r['M']/r['I']/rho(r['d']),r
if __name__=='__main__':
    rng=np.random.default_rng(1)
    # validation: small amplitude optimal tube flux from the linear problem reproduces rho(d)
    print('linear optimum fed to the nonlinear tube code')
    for d in (3.,10.,30.,100.):
        w,v,_=norm(K2,d,4096,vec=True); a=CubicSpline((np.arange(4096)+.5)/4096,v*np.sqrt(4096/d)*np.sign(v[0]))
        for m in (1e-6,1e-3,1e-2,.1):
            r=tube(lambda t:np.array([np.sqrt(2*m)*a(t)]),d,N=80); 
            print('  V=%5g M=%.4g d=%.5f I=%.5g  flux/mass resid %.1e  (M/I)/rho(d)=%.7f  bound ok %s'%(d,r['M'][0],r['d'][0],r['I'][0],(r['Iflux']/r['I']-1)[0],(r['M']/r['I']/rho(r['d']))[0],r['M'][0]/r['I'][0]>(1+r['d'][0]/np.pi)**-2))
    print('optimised profiles (4 random starts, 7 modes)')
    for V in (3.,10.,30.):
        for M0 in (1e-4,1e-2,.1,.5):
            best=None
            for st in range(4):
                c=rng.normal(size=J)/np.arange(1,J+1)
                def fg(c):
                    h=1e-5; B=np.vstack([c,c+h*np.eye(J),c-h*np.eye(J)]); f,_=run(B,M0,V,N=40,nt=int(6*V)+60); 
                    if not np.isfinite(f).all(): return 1e3,np.zeros(J)
                    return f[0],(f[1:J+1]-f[J+1:])/(2*h)
                o=minimize(fg,c,jac=True,method='BFGS',options=dict(maxiter=60,gtol=1e-6))
                if best is None or o.fun<best.fun: best=o
            f,r=run(best.x[None],M0,V,N=80)
            print('  V=%g M=%g -> d=%.4f I=%.4g min (M/I)/rho(d)=%.6f  (coarse %.6f)'%(V,M0,r['d'][0],r['I'][0],f[0],best.fun),flush=True)
