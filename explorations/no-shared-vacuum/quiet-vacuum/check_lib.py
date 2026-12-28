"""Check quad_abs against a full solve on a small web, for SJ and for the weighted recipe, and check W is a state."""
from web4 import *
rng=np.random.default_rng(3); p,T=sprinkle(4,900,rng); D=link_rule(p,sys.argv[1]); s0=1.5; F,c=blobs(p,T,s0,1.4,rng); lam=1/((1/(4*pi*s0*s0))**2)  # so that the kernel is exp(-d^2/4 s0^2)
K=(c*lam*(F@F.T)).toarray(); d2=((p[:,None]-p[None])**2).sum(2); print("kernel vs exp(-d^2/4s0^2): max error",abs(K-np.exp(-d2/(4*s0*s0))).max())
A=1j*D.toarray(); f=np.exp(-(p**2).sum(1)/8); f2=np.eye(900)[450]
for nm,G in (("SJ",np.eye(900)),("smooth first",np.eye(900)+K)):
    l,U=np.linalg.eigh(G); h=U*l**.5@U.T; hi=U/l**.5@U.T; m,V=np.linalg.eigh(h@A@h); W=hi@((V*np.maximum(m,0))@V.conj().T)@hi
    print(nm,"commutator error",abs(W-W.T-A).max(),"full",[(x@W@x).real for x in (f,f2)],"lanczos",quad_abs(D,np.c_[f,f2],None if nm=="SJ" else (F,c*lam)))
