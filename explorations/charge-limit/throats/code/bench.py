import time;from shoot import *
t=time.time()
for tol in (1e-26,):
    Q_.setp(8,'1.02',tol);o=Q_.triple(.28368,.28371,6.7026*1,6.7029*1,105);print('quad shoot D=8 x=1.02: phi0=%.17f(+%.1e) qB0=%.17f r=%.17f s=%.2f w=%.1e bracket=%.1e'%(o[0],o[1],o[2],o[4],o[9],o[10],o[11]),time.time()-t,flush=True)
