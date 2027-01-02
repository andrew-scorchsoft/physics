"""D501 numerical selected annulus generating trace; D373 determinant used unchanged."""
from pathlib import Path
import sys, math
import numpy as np
import mpmath as mp
# Resolve the existing D373 solver in the repository, or explicit scratch argument.
prior = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"d373"
sys.path.insert(0,str(prior))
from check_twist import correction
mp.mp.dps=40

def scalar(A,b,gap,sigma,N,order):
    y=math.exp(gap); Q=math.exp(sigma); Ai=A/y
    u=A*Ai*Q; v=b*b*Q
    d=math.sqrt((1-u-v)**2-4*u*v)
    f=(1-u-v+d)/2
    ri=-b*A*Q/f;ro=-f/(Ai*b*Q)
    lam=4*u/(1+u-v+d)**2
    K=(1-ri)/(1-ro);eta=K*(y-ro)/(y-ri)
    ell=-math.log(lam); arcN=ell+math.log(eta)
    # exact trace-class relative scalar determinant, finite numerical projection
    _,_,Bm=correction(ell,math.pi,arcN/2,N,order,'N')
    d0=np.sqrt(np.pi/2*np.arange(1,N+1))
    sign,ld=np.linalg.slogdet(np.eye(N)+Bm/d0[:,None]/d0[None,:])
    assert sign==1
    arc=(arcN/(2*np.pi))**(-.5)*np.exp(-2*ld)
    mlam=mp.mpf(lam); meta=mp.mpf(eta); mK=mp.mpf(K)
    nome=mp.sqrt(mlam); zz=mp.log(meta)/(2j*mp.pi)
    th=lambda n,z:mp.jtheta(n,mp.pi*z,nome)
    E=th(1,zz)/(mp.pi*mp.jtheta(1,0,nome,1))
    P=mp.pi*mp.jtheta(1,mp.pi*zz,nome,1)/th(1,zz)
    r=th(2,0)/th(2,zz)
    mean=r*(P+4j*mp.pi*sum((1-meta**(-2*j))*mK**(2*j)/(1-mlam**(2*j)) for j in range(1,25)))
    ded=mlam**(mp.mpf(1)/24)*mp.nprod(lambda n:1-mlam**n,[1,mp.inf])
    spin=-th(2,0)**2*th(2,zz/2)**2
    raw=(1j*mp.exp(-1j*mp.pi/4)/(16*mp.pi))*ded**-6*th(4,0)**-2*mp.sqrt(E)*arc*spin*mean
    assert abs(raw.imag)<mp.mpf('1e-20')*max(1,abs(raw.real))
    return float(raw.real),ell

def trace(A,b,gap,Q,N,order,eps):
    sig=math.log(Q)
    plus=np.array(scalar(A,b,gap+eps,sig,N,order));minus=np.array(scalar(A,b,gap-eps,sig,N,order))
    dg=(plus-minus)/(2*eps)
    plus=np.array(scalar(A,b,gap,sig+eps,N,order));minus=np.array(scalar(A,b,gap,sig-eps,N,order))
    dq=(plus-minus)/(2*eps)
    F=dq[0]*dg[1]-dg[0]*dq[1]
    L=gap-2*math.log(A)-sig-4*math.log(math.cosh(gap/4))
    H=math.cosh(gap/2); I=1/(4*math.sinh(gap/2)**2)
    ground=math.pi**2*((1+H)*I/L**2-1/L**3)
    return F,ground

# α=3 actual a and allowed B in a compact central subinterval. Constant B
# locally at these two interior sample points is permitted by smooth germ interpolation.
A=37/105; b=.175
for y,Q in ((1.5,.12),(4.5,.12),(4.5,.03),(4.5,.005)):
    gap=math.log(y)
    F,g=trace(A,b,gap,Q,72,192,2e-4)
    F2,g2=trace(A,b,gap,Q,96,256,1e-4)
    assert abs(g-g2)<1e-12
    assert abs(F-F2)<2e-5*max(1,abs(F2)),(F,F2)
    assert abs(F2-g)>20*abs(F-F2)+1e-6,(F,F2,g)
    print("y",y,"Q",Q,"trace",F2,"known ground",g,"higher-level residual",F2-g,"convergence",abs(F-F2),flush=True)
print("PASS converged relative selected all-level trace differs from its independently normalized ground in true-stub samples")
