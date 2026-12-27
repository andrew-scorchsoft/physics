from seed import *
f,rp,zc,dl,z=sys.argv[1],*map(float,sys.argv[2:6]); d=pickle.load(open('../cl-heavy/'+f,'rb'))
g,U=seed(d,8.,8.,rp,16,44,zc=zc,dl=dl); g.setref(U); w=dip(g); val=(w*U).sum()
r=g.newton(U,free='z0',con=(w,0.,val),itmax=12,verb=1,cap=.3) if z else g.newton(U,itmax=12,verb=1,cap=.3)
print(None if r is None else fmt(g.info(r)))
