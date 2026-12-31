import numpy as np,itertools
from model import *
rng=np.random.default_rng(1)
exec(open('t1_susy.py').read().split('c2=')[0].split('# relative')[1].split('\n',1)[1])
c2=rng.normal(size=6);r=rng.normal(size=4);w1=rng.normal(size=2)+1j*rng.normal(size=2)
W0=(abs(w1)**2).sum()
for s1,s2,s3 in itertools.product((1,-1),repeat=3):
  for y4 in (1j,-1j):
    m=Model(2,cenA=False,s1=s1,s2=s2,s3=s3)
    M=m.M.copy(); o=8*m.nC+8*m.nA; M[:,o:,o:]*=y4
    chi=np.array([np.diag([0,c]) for c in c2]);a=np.array([np.diag([0,c]) for c in r]);w=np.array([[w1[0],0],[w1[1],0]])
    F=np.einsum('i,ijk',cfg(m,chi,a,w),M);G=F.conj().T@F
    nl=8*m.nC
    sv=np.linalg.eigvalsh(G);u=np.unique(np.round(sv,6),return_counts=True)
    print(s1,s2,s3,y4,'|cross lam-(th,mu)|=%.6f'%abs(G[:nl,nl:]).max(),[(float(v),int(n)) for v,n in zip(*u)][2:])
print(4*c2@c2+r@r,W0)
