import numpy as np,itertools
from model import *
rng=np.random.default_rng(1)
# pfaffian unit test
A=rng.normal(size=(8,8));A=A-A.T;print('pf^2/det',pf(A)**2/np.linalg.det(A))
# k=1: Pf (lambda,mu) = +-(wbar w)^4
m=Model(1);x=rng.normal(size=m.nb);Mx=np.einsum('i,ijk',x,m.M);w2=(x[m.oW:]**2).sum()
print('k=1 Pf/(wbar w)^4 =',pf(Mx)/w2**4,'  S_B check',m.SB(x),(x[m.oC:m.oW]**2).sum()*w2+w2**2/16)
# relative signs: k=2 test: chi=diag(0,chi2), a=diag(0,r), w=(w1,0): masses of the 12-sector must be degenerate
def cfg(m,chi,a,w):
    x=np.zeros(m.nb)
    for i in range(6):x[m.oC+i*m.nC:m.oC+(i+1)*m.nC]=[np.trace(chi[i]@t).real for t in m.TC]
    for i in range(4):x[i*m.nA:(i+1)*m.nA]=[np.trace(a[i]@t).real for t in m.TA]
    for ad in range(2):
        for i in range(m.k):x[m.oW+(ad*m.k+i)*2]=w[ad,i].real;x[m.oW+(ad*m.k+i)*2+1]=w[ad,i].imag
    return x
c2=rng.normal(size=6);r=rng.normal(size=4);w1=rng.normal(size=2)+1j*rng.normal(size=2)
for s1,s2,s3 in itertools.product((1,-1),repeat=3):
    m=Model(2,cenA=False,s1=s1,s2=s2,s3=s3)
    chi=np.array([np.diag([0,c]) for c in c2]);a=np.array([np.diag([0,c]) for c in r]);w=np.array([[w1[0],0],[w1[1],0]])
    sv=np.linalg.svd(np.einsum('i,ijk',cfg(m,chi,a,w),m.M),compute_uv=False)
    u=np.unique(np.round(sv**2,8),return_counts=True)
    print(s1,s2,s3,[(float(v),int(n)) for v,n in zip(*u)])
print('chi^2=%.6f r^2=%.6f W0=%.6f; 4chi^2=%.6f'%(c2@c2,r@r,(abs(w1)**2).sum(),4*c2@c2))
