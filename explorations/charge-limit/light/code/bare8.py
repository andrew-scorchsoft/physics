# bare7.py src name amax da : hairless branch by natural steps in amplitude
from light import *
b=Br.load(sys.argv[1],sys.argv[2],'a'); b.name=sys.argv[2]; b.U[...,6]=0; amax,da=float(sys.argv[3]),float(sys.argv[4]); ny,nt=int(os.environ['NY']),int(os.environ['NT']); a=b.a; X=None; c=[0]
while a<amax-1e-9 and da>5e-4:
    V=b.U.copy(); a1=min(a+da,amax)
    if X is not None: V=V+(a1-a)*X
    V[:,0]=b.g.dbc(a1)[:,0]; r=b.g.solve(V,a1,itmax=12)
    if r is None or r[0][...,LG].min()<=0: da/=2; continue
    b.U=r[0]; b.U[...,6]=0; b.a=a=a1; b.tan=None; b.cur=None; ok=b.regrid(ny,nt,float(os.environ['AL']),(.55,.25,1.)) if not c[0] else 0; c[0]=1; b.U[...,6]=0; d=b.rec('BARE da %.4f'%da); b.save('last'); X=b.g.lin(b.U,b.a)[1][1]; print('   sens %.3g'%np.abs(X[...,:5]).max(),flush=True)
print('END',a)
