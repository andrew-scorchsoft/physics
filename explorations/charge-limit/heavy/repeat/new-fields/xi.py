from meas import *
import sys
for f in sys.argv[1:]:
    P,u,a,q2,z=load(f); d=P.diag(u,q2); x=np.abs(d['xi2']).reshape(P.nR,-1); Rc=geom(P,u,q2)[1]; i,j=np.unravel_index(x.argmax(),x.shape); print(f,'a %.2f max %.1e at R %.3f c %+.3f | R<3Rc: %.1e | R<.3: %.1e | side facing boundary (c<0): %.1e'%(a,x.max(),P.R[i],P.c[j],x[P.R<3*Rc].max(),x[P.R<.3].max(),x[:,P.c<0].max()))
