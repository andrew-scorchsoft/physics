from light import *
np.set_printoptions(precision=2,linewidth=170)
b=Br.load('sol/p12b_k002.pkl','x','q'); b.tangent(-1); g=b.g; tU,tl=b.tan
for h in (.0,.03,.12):
  for nm,V in (('lin',b.U+h*tU),('log',ladd(b.U,h*tU))):
    q0=g.q; g.q=q0+h*tl*2/SQ; R=np.abs(g.F(V,b.a)[0]); g.q=q0; m=R.max((0,1)); print(h,nm,m); f=m.argmax(); i,j=np.unravel_index(R[...,f].argmax(),R.shape[:2]); print('   y %.4f th %.4f'%(g.y[i],g.th[j]), R[i,1:,f][::-1][:12])
T=tU; i=np.abs(T[...,3]).max(1).argmax(); print('tangent near axis at y',g.y[i]); 
for j in range(g.nt-1,g.nt-12,-1): print('%.4f'%g.th[j],b.U[i,j],T[i,j])
i=np.abs(g.ax(T)[:,1]/b.U[:,-1,1]).argmax(); print('rel tangent',i,g.y[i]); print((T/ (abs(b.U)+1e-3))[max(i-6,0):i+7,-1])
