from hair import *
d=pickle.load(open(sys.argv[1],'rb')); g=G3(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=lambda R:(1+R*R)**(-4.)); g.setref(d.get('Ur')); U=d['U']; R,dd=g.F(U,d['a']); x=dd['xi2'].reshape(g.ny-2,g.nt-1); i,j=np.unravel_index(x.argmax(),x.shape); print('grid',g.ny,g.nt,g.al,'xi2 max',x.max(),'R',g.R[1+i],'theta',g.th[1+j],'j',j,'y',g.y[1+i])
N=2*g.nt-1; vf=np.cos(np.pi*np.arange(N+1)/N)
for r in (i+1,U[...,6].max(1).argmax()):
  for f in (1,2,3,6):
    w=np.concatenate([U[r,:,f],U[r,::-1,f]]); c=np.linalg.solve(np.cos(np.outer(np.arccos(vf),np.arange(N+1))),w)[::2]; print('R %.2f f%d'%(g.R[r],f),' '.join('%.0e'%abs(q) for q in c[::3]))
A=g.ax(U); 
k=slice(max(i-8,0),i+9); print('dy',np.round(np.diff(g.y[k]),5)); print('Q2 ax',np.round(A[k,2],3)); print('Q3',np.round(A[k,3],2)); print('Phi',np.round(A[k,6],3))
