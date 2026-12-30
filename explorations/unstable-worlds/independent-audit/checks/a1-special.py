"""points where a flux vanishes and/or two radii coincide; maxima of the lowest mode over each component"""
from scan import *
from scipy.optimize import minimize_scalar
np.set_printoptions(linewidth=150,precision=6,suppress=True)
q1=lambda s1,s2:x2(A_of_s(s1,s2))[0][0]
def eqs(a,b):   # f1=0 means q1=0 and f2=-f3; Sigma and q1 are tangent there, so solve these two instead
    A=A_of_s(a,b); x=x2(A)[0]; return (x[0],x[1]*A[1]**2-x[2]*A[2]**2)
bz=mp.findroot(eqs,(12.80,2.4425))
pts={'boomerang f1=0':(bz[0],bz[1]),'triangle vertex a2=a3,f1=0':(mp.findroot(lambda x:S(x,1),5.784),mp.mpf(1)),
 'boomerang tip a1=a2,f3=0':(mp.findroot(lambda x:S(x,x),4.6271),)*2}
for nm,a in pts.items():
    b,m,out,i=analyse(a,verbose=False)
    print(nm,[mp.nstr(t,12) for t in a],'f',np.round(b.fl,7),'count',i['count'],'gauge',i['gauge'],'gres %.0e'%i['gres'],'min kinetic %.3f'%min(min(o[3]) for o in out if abs(o[0])>1e-6))
    print('   ',[(round(o[0],8),o[2]) for o in out],flush=True)
for nm,g,br in [('triangle',lambda s2:mp.findroot(lambda x:S(x,s2),3.1-(s2-1.42)*4),(1.36,1.42,1.48)),('boomerang',lambda s2:mp.findroot(lambda x:S(x,s2),5.7-(s2-3.1)*4),(2.99,3.08,3.17))]:
    r=minimize_scalar(lambda s2:-low((g(mp.mpf(s2)),mp.mpf(s2)))[1][0],bracket=br,tol=1e-4,options=dict(maxiter=9))
    print('max over',nm,'of lowest m2L2 = %.7f at s=(%.5f,%.5f)'%(-r.fun,float(g(mp.mpf(r.x))),r.x),flush=True)
