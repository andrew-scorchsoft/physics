from light import *; from res import err
np.set_printoptions(precision=4,linewidth=200,suppress=True)
b=Br.load(sys.argv[1],'x'); g=b.g; A=g.ax(b.U); _,d=g.F(b.U,b.a); K=kret(d).reshape(g.ny-2,g.nt-1)[:,-1]; x=np.abs(d['xi2']).reshape(g.ny-2,g.nt-1); s=int(sys.argv[2])
sl=np.r_[0,np.cumsum(.5*(np.sqrt(A[2:-1,1])+np.sqrt(A[1:-2,1]))*np.diff(np.log(g.R[1:-1])))]
print('  y      R    proper  Q0     Q1     Q2    Q3    Q4   A    Phi   K  xi2')
for i in range(3,g.ny-1,s): print('%.4f %.3f %.3f'%(g.y[i],g.R[i],sl[i-1]),A[i],'%.4g %.0e %.3f'%(K[i-1],x[i-1].max(),g.th[1+x[i-1].argmax()]))
i=np.argmin(abs(g.R-float(sys.argv[3]))); print('angular at R*',g.R[i]); 
for j in range(1,g.nt,2): print('%.4f'%g.th[j],b.U[i,j])
print(err(b))
