from heavy import *
import saddle as sd, star
from scipy.optimize import brentq
s,u0,X0,det=findc(4,70,16.,2.,-.09)
def c(d):
    s=Heavy(d,70,16.,2.);u,X,*_=saddle(s,ua[0],ua[1]);return u[-1]
# walk to 3.3
u,X=u0,X0
for d in np.arange(3.9,3.2,-.1):
    s=Heavy(d,70,16.,2.);u,X,*_=saddle(s,u,X)
ua=(u,X);print('zero of c at d=',brentq(c,3.18,3.3,xtol=1e-7),flush=True)
# finite Delta stars in higher d by continuation in d then Delta, at Delta=8 from d=4
s=star.Star(4,8.,60);pts=sd.trace(s,np.sqrt(41.9),ds=.04,nmax=90)
i=min(range(5,len(pts)),key=lambda i:np.linalg.norm(pts[i][2][-1]));u,X,*_=sd.saddle(s,pts[i][1],pts[i][0])
f=lambda u,d,D:u[-1]/(D*np.sqrt((d-2)/(d-1)))
print('d=4 D=8',f(u,4,8.),flush=True)
for d in np.arange(4.25,7.01,.25):
    s=star.Star(d,8.,60);u,X,*_=sd.saddle(s,u,X);print('d=%.2f D=8 ratio %.6f'%(d,f(u,d,8.)),flush=True)
