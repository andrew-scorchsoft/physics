from hair import *
d=pickle.load(open(sys.argv[1],'rb')); g=G3(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=lambda R:(1+R*R)**(-4.)); g.setref(d.get('Ur')); U=d['U']; print('a',d['a'])
A=g.ax(U); print('   y R Q0..Q6 axis')
for k in range(0,g.ny,3): print('%.4f %.3f'%(g.y[k],g.R[k]),np.round(A[k],4))
N=2*g.nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); i=A[1:-1,0].argmin()+1
for f in range(7):
    w=np.concatenate([U[i,:,f],U[i,::-1,f]]); c=np.linalg.solve(np.cos(np.outer(np.arccos(vf),np.arange(N+1))),w)[::2]; print('R %.2f f%d'%(g.R[i],f),' '.join('%.0e'%abs(q) for q in c[::3]))
i2=i
print('theta profile at Rmin'); 
for j in range(0,g.nt,2): print('%.4f'%g.th[j],np.round(U[i,j],4))
R,dd=g.F(U,d['a']); x=dd['xi2'].reshape(g.ny-2,g.nt-1); i,j=np.unravel_index(x.argmax(),x.shape); print('xi2 max at R',g.R[1+i],'theta',g.th[1+j],'j',j)
