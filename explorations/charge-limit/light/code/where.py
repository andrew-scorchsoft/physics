from hair import *
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); g=G3(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=lambda R:(1+R*R)**(-4.)); U=d['U']; g.setref(d.get('Ur')); R,dd=g.F(U,d['a']); x=np.abs(dd['xi2']).reshape(-1,g.nt-1); print(f,g.ny,g.nt,g.al)
    for j in np.argsort(x.ravel())[::-1][:3]: i,k=np.unravel_index(j,x.shape); print('  xi2 %.1e R %.3f th %.4f'%(x[i,k],g.R[i+1],np.arccos(min(1,g.z[k+1]))),end='')
    print('\n  max over theta by R:',' '.join('%.2f:%.0e'%(g.R[i+1],x[i].max()) for i in range(0,x.shape[0],8)))
    print('  axis: R:Q0,Q1,Q2,Q3,Phi',end=' '); A=g.ax(U)
    for r in (.7,1.,1.2,1.5,1.8,2.2,3.): i=np.argmin(abs(g.R-r)); print('%.2f:%.4f,%.2f,%.1f,%.0f,%.3f'%(g.R[i],A[i,0],A[i,1],A[i,2],A[i,3],A[i,6]),end=' | ')
    print()
