"""After-the-fact comparison with SWY App. B integrand: (1/x)(pi/2K)^2(1-E/((1-x)K)) = d/dx F^-2,
and the single-ordering total built from their printed data (units 1/C_{D2})."""
from mpmath import *; import numpy as np
mp.dps=20
F=lambda x: hyp2f1(.5,.5,1,x)
g=lambda x:(pi/2/ellipk(x))**2*(1-ellipe(x)/((1-x)*ellipk(x)))/x
for x in (.1,.5,.9): print(x,nstr(g(mpf(x)),12),nstr(diff(lambda y:F(y)**-2,mpf(x)),12))
print("int_0^{1-1e-12} =",nstr(quad(g,[1e-15,.5,.9,.99,.9999,1-mpf(10)**-8,1-mpf(10)**-12]),8)," F^-2(1-1e-12)-1=",nstr(F(1-mpf(10)**-12)**-2-1,8),"(-> -1 only like 1/log^2)")
e=np.array([[0,1],[-1,0]]); ed=-e
s=[np.eye(2),-1j*np.array([[0,1],[1,0]]),-1j*np.array([[0,-1j],[1j,0]]),-1j*np.array([[1,0],[0,-1]])]
M=sum(m@e@m.T for m in s); print("sbar.eps.sbar^T / eps_dotted =",(M[0,1]/ed[0,1]).real)
E4=lambda a,b,c,d:np.einsum(a+','+b+'->'+'abcd',c,d)
e12e34=np.einsum('ab,cd->abcd',ed,ed);e13e24=np.einsum('ac,bd->abcd',ed,ed);e14e23=np.einsum('ad,bc->abcd',ed,ed)
ours=-(1/8)*(-(e12e34+2*e14e23))      # -2 alpha1(2 d14d23 - d12d34), alpha1=1/16, d12d34=e12e34, d14d23=-e14e23
# minus sign so that both are written as -(1/8)[e12e34-2e13e24]:
ours=-(1/8)*(e12e34-2*e13e24)
chk=2/16*(e12e34+2*e14e23); print("ours two forms agree:",np.allclose(ours,chk))
c4=(1/16)*(-4)*(-1)
for lab,sg in (("printed '-1/4a' <..>' already contains overall minus",+1),("overall minus applied again",-1)):
    tot=-(1/8)*e12e34+sg*c4*e13e24
    print(lab,"-> single ordering equals ours:",np.allclose(tot,ours))
sw=lambda T:np.einsum('adcb->abcd',T)
for sg in (1,-1):
    tot=-(1/8)*e12e34+sg*c4*e13e24; print("k=N=1 sum same as printed total:",np.allclose(tot+sw(tot),-(1/8)*(e12e34+sw(e12e34))))
