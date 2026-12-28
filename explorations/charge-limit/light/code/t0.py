from light import *
t=time.time(); on=onset(2.,2.,8.,'A'); print('onset',on[0],time.time()-t)
a0,d,g0=on; r=g0.newton(d['U'],min(a0,d['a']))
g=mk(84,28,2.6,(.62,.12,2.5)); U=regrid(g0,r[0],g); t=time.time(); r=g.newton(U,a0,verb=1); print('t',time.time()-t); U=r[0]
g._a=a0; X=mode(g,U) if False else None
# null mode: put in by inverse iteration
R,dd,c=g.F(U,a0,True); X=np.zeros(g.shape); X[1:-1,1:,6]=np.exp(-(np.log(g.R[1:-1,None]))**2)*g.z[None,1:]
for k in range(4):
    X[0]=X[-1]=0; X[:,0]=0; Y=g.btsolve(c,X.reshape(-1,1))[:,0].reshape(g.shape); X=Y/np.abs(Y[...,6]).max()
X=X[...,6]; X*=np.sign(X.flat[np.abs(X).argmax()]); j=np.unravel_index(np.abs(X).argmax(),X.shape); amp=.06
V=U.copy(); V[...,6]=amp*X; W=np.zeros(g.shape); W[j[0],j[1],6]=1.
r=g.solve(V,a0,con=(W,0.,amp),itmax=15,verb=1); b=Br(g,r[0],r[1],'w100'); b.tangent()
if b.tan[0][...,6].sum()<0: b.tan=(-b.tan[0],-b.tan[1])
b.rec('start'); b.save('start'); print(time.time()-t)
