from thr import *
for f in sys.argv[1:]:
    P,u,a,q2,z=load(f); V=lg.legvander(P.y,P.nc-1); d=P.diag(u,q2); x=np.abs(d['xi2']); print(f,a)
    co=np.einsum('ij,kjf->kif',np.linalg.inv(V),u); T=np.abs(co[:,-4:]).max(1)
    for i in range(0,P.nR,max(1,P.nR//14)): j=x[i].argmax(); print('  R %.4f xi2 %.1e at c %+.3f  tails'%(P.R[i],x[i,j],P.c[j]),' '.join('%.0e'%v for v in T[i]),' avg u',' '.join('%+.2f'%v for v in P.wt/2@u[i]),'| spread',' '.join('%.2f'%v for v in np.ptp(u[i],axis=0)))
