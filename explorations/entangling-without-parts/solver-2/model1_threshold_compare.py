"""Fair comparison for model1_threshold.py: the slaved kernel's threshold in the SAME late-time window t=4..8, and at short times;
direct comparison of negativity curves; cross-check of the block code against the full Liouvillian (model1_reduced)."""
import numpy as np
from common import neg
import model1_threshold as T, model1_reduced as R
s=np.array([1.,-1.]);a,b=[x.ravel() for x in np.meshgrid(s,s,indexing='ij')];da=a[:,None]-a;db=b[:,None]-b
def slaved(g,t,extra=0.):   # half-difference vectors: |.|^2=3/16, overlap -1/16 (up to sign convention); J=g2*overlap
    G=g*(3/16+extra/16);c=g*(-1/16+extra/16);J=-1/16
    return neg(np.exp(t*(-.5*G*(da**2+db**2)-c*da*db-1j*J*(np.multiply.outer(a*b,np.ones(4))-a*b)))/4,2,2)
def bis(f):
    lo,hi=0,1
    for _ in range(30):
        m=(lo+hi)/2
        if f(m)>1e-9: lo=m
        else: hi=m
    return lo
ts=np.linspace(4,8,9)
for ex,l in ((0,"adiabatic"),(.5,"sudden")): print(l,"slaved: window threshold %.4f, short-time threshold %.4f"%(bis(lambda g:max(slaved(g,t,ex) for t in ts)),bis(lambda g:slaved(g,.01,ex)*1e3)))
for K,M in ((1,5),(4,5),(16,6),(40,7)):
    tt=np.linspace(0,8,17);F=T.traces(K,.1,tt,True,M);print("K=%g gamma=0.1 dynamical"%K,np.round([neg(F[i],2,2) for i in (2,4,8,12,16)],4))
print("slaved                    ",np.round([slaved(.1,t) for t in (1,2,4,6,8)],4))
es=list(range(-5,7));F=T.traces(1,.1,np.linspace(0,8,17),False,5)
r=R.run(1,1,0,es,.1,.1,4.,phi=np.linalg.eigh(sum(np.diag(.5*sum(T.fields(np.array(es),x,y)**2)) for x in(0,1) for y in (0,1))/4-.5*(np.eye(12,k=1)+np.eye(12,k=-1)))[1][:,0])
print("cross-check t=4 K=1: block code %.6f, Liouvillian %.6f"%(neg(F[8],2,2),R.negs(r,12)[0]))
print("\nsmall gamma, where the loop has not been heated far round the circle; slaved kernel with the 1.5x loop-noise term")
for K,M in ((10,6),(40,8)):
    for g in (.003,.01,.03):
        F=T.traces(K,g,np.linspace(0,8,17),True,M);print("K=%g gamma=%g dynamical"%(K,g),np.round([neg(F[i],2,2) for i in (2,4,8,16)],4)," slaved",np.round([slaved(g,t,.5) for t in (1,2,4,8)],4))
