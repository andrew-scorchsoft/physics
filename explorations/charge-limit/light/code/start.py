# start.py tag name : onset of the scalar at q_W for the edge field NPROF, first point on the branch, then follow in a
from light import *
DE=float(os.environ.get('DE','2'))
tag,name=sys.argv[1:3]; amax=float(sys.argv[3]); NY=int(os.environ.get('NY',100)); NT=int(os.environ.get('NT',36))
on=onset(DE,DE,NN,tag); a0,d,g0=on; print('onset',NN,a0,flush=True); r=g0.newton(d['U'],min(a0,d['a']))
g=mk(NY,NT,3.4,tuple(map(float,os.environ.get('SPAR','.6,.25,1.').split(','))),DE,DE); U=regrid(g0,r[0],g); r=g.newton(U,a0); U=r[0]
R,dd,c=g.F(U,a0,True); X=np.zeros(g.shape); X[1:-1,1:,6]=np.exp(-(np.log(g.R[1:-1,None]))**2)*g.z[None,1:]
for k in range(8):
    X[0]=X[-1]=0; X[:,0]=0; Y=g.btsolve(c,X.reshape(-1,1))[:,0].reshape(g.shape); X=Y/np.abs(Y[...,6]).max()
X=X[...,6]; X*=np.sign(X.flat[np.abs(X).argmax()]); j=np.unravel_index(np.abs(X).argmax(),X.shape); amp=.06
V=U.copy(); V[...,6]=amp*X; W=np.zeros(g.shape); W[j[0],j[1],6]=1.
r=g.solve(V,a0,con=(W,0.,amp),itmax=15); b=Br(g,r[0],r[1],name); b.tangent()
if b.tan[0][...,6].sum()<0: b.tan=(-b.tan[0],-b.tan[1])
b.rec('start'); b.save('k000'); print(run(b,h=2.,hmax=10.,nmax=60,tmax=3600,stop=lambda b:b.a>amax,ny=NY,nt=NT))
