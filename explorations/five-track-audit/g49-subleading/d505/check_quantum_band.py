"""D505 finite local cell transport, numerical Stokes fixture (not a physical coefficient)."""
from pathlib import Path
import runpy, sys, math
import numpy as np
from numpy.polynomial.legendre import leggauss
# D501's reviewed common scalar and determinant conventions; run its own guard too.
root=Path(__file__).resolve().parents[1]
prior=Path(sys.argv[1]) if len(sys.argv)>1 else root/'d501'
det=Path(sys.argv[2]) if len(sys.argv)>2 else root/'d373'
sys.argv=[str(prior/'check_relative_trace.py'),str(det)]
scalar=runpy.run_path(str(prior/'check_relative_trace.py'))['scalar']

A=37/105;b=.175
a=math.log(1.35);c=math.log(1.65);sigma0=math.log(.04)
def bump(g):
    t=(2*g-a-c)/(c-a)
    if abs(t)>=1: return 0.,0.
    d=.15*math.exp(1-1/(1-t*t))
    return d,-d*4*t/((c-a)*(1-t*t)**2)

def base(g,sig):
    Q=math.exp(sig);Ai=A*math.exp(-g);u=A*Ai*Q;v=b*b*Q
    d=math.sqrt((1-u-v)**2-4*u*v);F=(1-u-v+d)/2
    lam=u/(F+u)**2; x=b*A*Q/F
    eta=math.exp(-g)*((1+x)/(1+x*math.exp(-g)))**2
    return -math.log(lam),-math.log(eta)

def nodes(lo,hi,n):
    xx,ww=leggauss(n)
    return zip(lo+(hi-lo)*(xx+1)/2,(hi-lo)*ww/2)

def numerical(N,order,n,eps):
    area=0.;edge=0.
    for g,wg in nodes(a,c,n):
        delta,der=bump(g);lo=sigma0-delta
        def val(sig): return scalar(A,b,g,sig,N,order)[0]
        dLg=lambda sig:(base(g+eps,sig)[0]-base(g-eps,sig)[0])/(2*eps)
        dLs=lambda sig:(base(g,sig+eps)[0]-base(g,sig-eps)[0])/(2*eps)
        # Top-minus-bottom, each parameterized by increasing g.
        edge+=wg*(val(sigma0)*dLg(sigma0)-val(lo)*(dLg(lo)-der*dLs(lo)))
        for sig,ws in nodes(lo,sigma0,5):
            dg=(scalar(A,b,g+eps,sig,N,order)[0]-scalar(A,b,g-eps,sig,N,order)[0])/(2*eps)
            ds=(val(sig+eps)-val(sig-eps))/(2*eps)
            area+=wg*ws*(ds*dLg(sig)-dg*dLs(sig))
    print("finite band",N,order,n,"interior",area,"oriented edge",edge,"error",abs(area-edge),flush=True)
    return area,edge

# Compact interface, all old-radius circles are strictly in the same safe strip.
for g in np.linspace(a,c,13):
    de,_=bump(g)
    for sig in np.linspace(sigma0-de,sigma0,7):
        Q=math.exp(sig);Ai=A*math.exp(-g);u=A*Ai*Q;v=b*b*Q
        d=math.sqrt((1-u-v)**2-4*u*v);F=(1-u-v+d)/2
        ri=-b*A*Q/F;ro=-F/(Ai*b*Q);K=(1-ri)/(1-ro)
        ell,dgap=base(g,sig);lam=math.exp(-ell);eta=math.exp(-dgap)
        for r in np.linspace(.5*math.sqrt(math.exp(sigma0))*math.exp(-.1),.5,7):
            w=r*np.exp(2j*np.pi*np.arange(100)/100)
            Om=K*(1-(b-Ai*ro)*w)/(1-(b-Ai*ri)*w)
            assert lam<min(abs(Om)) and max(abs(Om))<eta
    S=g-2*math.log(A);Cv=b*b*math.exp(S);Cx=b*A*math.exp(S)
    M=max(1,Cv,Cx) # A,b constant, derivatives equal Cv,Cx
    assert math.exp(sigma0-S)<1/(100*M)
x=numerical(40,128,24,1e-4)
y=numerical(56,160,36,5e-5)
assert abs(x[0]-y[0])<2e-4*max(1,abs(y[0]))
assert abs(y[0]-y[1])<5e-5*max(1,abs(y[0]))
assert abs(y[0])>1e-3
print("PASS compact nonzero signed band equals opposite oriented sewing loss; numerical CFT fixture")
