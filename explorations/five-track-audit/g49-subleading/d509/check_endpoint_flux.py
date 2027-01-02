"""D509 complementary covariance and mixed-end selected contour check."""
from pathlib import Path
import runpy,sys,math
import numpy as np
import mpmath as mp
from scipy.special import ellipk
root=Path(__file__).resolve().parents[1]
prior=Path(sys.argv[1]) if len(sys.argv)>1 else root/'d501'
det=Path(sys.argv[2]) if len(sys.argv)>2 else root/'d373'
sys.argv=[str(prior/'check_relative_trace.py'),str(det)]
mod=runpy.run_path(str(prior/'check_relative_trace.py'))
scalar,correction=mod['scalar'],mod['correction']
mp.mp.dps=40

def geometry(A,b,g,Q):
    y=math.exp(g);Ai=A/y;u=A*Ai*Q;v=b*b*Q
    F=(1-u-v+math.sqrt((1-u-v)**2-4*u*v))/2
    lam=u/(F+u)**2;X=b*A*Q/F
    eta=((1+X)/(1+X/y))**2/y
    return lam,eta,-math.log(lam),-math.log(eta)

def ded_theta(lam):
    l=mp.mpf(lam);nome=mp.sqrt(l)
    ded=l**(mp.mpf(1)/24)*mp.nprod(lambda n:1-l**n,[1,mp.inf])
    return ded,mp.jtheta(2,0,nome),mp.jtheta(4,0,nome)

def complement(T,d,N=20,quad=100):
    # Pure NN boundary trace covariance, zero constant exact; α′=1.
    th=np.pi*(np.arange(quad)+.5)/quad
    t=(d/2)*np.cos(th);D=t[:,None]-t[None,:]
    s=np.pi*D/T
    ker=-2*np.log(np.sinc(s/np.pi))
    for n in range(1,500):
        q=np.exp(-4*np.pi*np.pi*n/T)
        c=2*q/(1-q)
        if c<1e-17:break
        ker+=2*c*(np.cos(2*np.pi*n*D/T)-1)/n
    E=np.sqrt(2)*np.cos(th[:,None]*np.arange(1,N+1)[None,:])/quad
    M=E.T@ker@E
    sq=np.sqrt(np.arange(1,N+1)/2)
    M=sq[:,None]*M*sq[None,:]
    I=np.eye(N)+M
    assert np.linalg.eigvalsh(I)[0]>0
    _,ld=np.linalg.slogdet(I)
    return np.exp(-2*ld),np.linalg.svd(M,compute_uv=False).sum()

def dir_reference(T,d,N,order):
    _,_,B=correction(T,math.pi,(T-d)/2,N,order,'N')
    sq=np.sqrt(np.pi/2*np.arange(1,N+1))
    _,ld=np.linalg.slogdet(np.eye(N)+B/sq[:,None]/sq[None,:])
    return ((T-d)/(2*np.pi))**(-.5)*np.exp(-2*ld)

alpha=3
for Q in (.01,.04):
    v=Q/(4*alpha**2);x=4*v/(1+v)**2;p=2*v/(1+v);M=math.pi/(2*ellipk(1-x))
    J=1-2*x/(1-x)+4*p*p/(1-p*p)
    P=-.5*M*M*J/(1+x)
    assert P<0
    vals=[]
    for g in (8,12,16):
        y=math.exp(g);s=2*y-1+2*math.sqrt(y*(y-1))
        A=(s+1)/(alpha*(s-1));b=(s+3)/(2*alpha*(s-1))
        val=scalar(A,b,g,math.log(Q),72,192)[0]
        vals.append(abs(val-P))
        print("mixed Q",Q,"g",g,"P",val,"limit",P,"ratio",val/P,flush=True)
    assert vals[2]<.002*abs(P) and vals[2]<vals[1]<vals[0]
    # Explicit neutral tail: λ independent of g; NN complement measure.
    for g,N in ((.10,96),(.04,128),(.015,224),(.006,384)):
        A=math.exp(g/2)/alpha;b=1/(2*alpha)
        lam,eta,T,d=geometry(A,b,g,Q);ded,t2,t4=ded_theta(lam)
        pe=float(-mp.pi**2*t2**4/(8*T**2*ded**12))
        detratio,tn=complement(T,d)
        Bn=float((d/(2*np.pi))**(-.5)*ded**-6*t4**2*np.pi**2/T**2*detratio)
        Bdirect=dir_reference(T,d,N,2*N+32)
        assert abs(Bn/Bdirect-1)<3e-6,(Bn,Bdirect)
        val=scalar(A,b,g,math.log(Q),N,2*N+32)[0]
        assert abs(val-pe/d)<.1*d
        assert tn<.1*d*d
        print("neutral Q",Q,"g",g,"complement/direct",Bn/Bdirect,"trace/d²",tn/d**2,"finite remainder/d",(val-pe/d)/d,flush=True)
print("PASS selected mixed limit and neutral complementary covariance normalization; numerical not global physical source")

# Joint mixed-degeneration check with very long remaining NN stub.
Q=1e-9;v=Q/(4*alpha**2);x=4*v/(1+v)**2;p=2*v/(1+v);M=math.pi/(2*ellipk(1-x))
P=-.5*M*M*(1-2*x/(1-x)+4*p*p/(1-p*p))/(1+x)
g=16;y=math.exp(g);s=2*y-1+2*math.sqrt(y*(y-1))
A=(s+1)/(alpha*(s-1));b=(s+3)/(2*alpha*(s-1))
val=scalar(A,b,g,math.log(Q),144,384)[0]
assert abs(val/P-1)<.002
print("joint mixed",Q,g,val/P)
# Complementary constraint estimate with unbounded-direction samples.
for T in (8,20,100):
    for d in (.01,.025):
        _,tn=complement(T,d)
        assert tn/d**2 < .2
        print("complementary long-cylinder sample",T,d,tn/d**2)

from scipy.integrate import quad
def mixed_side(sig):
    v=math.exp(sig)/(4*alpha**2);x=4*v/(1+v)**2;p=2*v/(1+v)
    M=math.pi/(2*ellipk(1-x));J=1-2*x/(1-x)+4*p*p/(1-p*p)
    return .5*M*M*J/(1+x)*(1+v)/(1-v)
def neutral_side_coeff(sig):
    u=math.exp(sig)/alpha**2;v=u/4;d=math.sqrt((1-u-v)**2-4*u*v)
    F=(1-u-v+d)/2;lam=u/(F+u)**2;ell=-math.log(lam)
    Fsig=(-(F+v)*u-(F+u)*v)/d
    ls=-1+2*(Fsig+u)/(F+u)
    X=2*v/F; dc=(1-X)/(1+X)
    ded,t2,_=ded_theta(lam)
    C=-mp.pi**2*t2**4/(8*ell**2*ded**12)
    return float(C*ls/dc)
hi=math.log(.04);m=quad(mixed_side,hi-.15,hi)[0];n=quad(neutral_side_coeff,hi-.15,hi)[0]
assert abs(m-.01070685553658426)<1e-12
assert abs(n-.10570581455253765)<1e-12
print("side magnitudes mixed",m,"neutral 1/g coeff",n)
