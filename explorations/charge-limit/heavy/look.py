from bare import *; import sys
d=pickle.load(open(sys.argv[1],'rb')); g=G2(d['nt'],d['y'],2,2.); g.mu=g.mu; U=d['U']
g2=G2(d['nt'],d['y'],2,2.,prof=lambda R:(1+R*R)**(-d['n']/2)); R,dd=g2.F(U,d['a']); x=dd['xi2'].reshape(g.ny-2,g.nt-1); i,j=np.unravel_index(x.argmax(),x.shape); print('xi2 max at R',g.R[1+i],'theta',g.th[1+j],'j',j)
N=2*g.nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); T=np.cos(np.outer(np.arange(0,N+1,2),np.arccos(vf)))
for r in (i+1,g.ny//2,g.ny*3//4):
  for f in (0,1,2,3,4,5):
    w=np.concatenate([U[r,:,f],U[r,::-1,f]]); c=np.linalg.solve(np.cos(np.outer(np.arccos(vf),np.arange(N+1))),w)[::2]; print('R %.2f f%d'%(g.R[r],f),' '.join('%.0e'%abs(q) for q in c[::3]))
print('y-ratio smoothness: axis'); A=g.ax(U)
for k in range(0,g.ny,5): print('%.4f %.3f'%(g.y[k],g.R[k]),np.round(A[k,:6],4))
