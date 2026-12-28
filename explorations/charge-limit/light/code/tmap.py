from light import *
print(fd2.gof(np.array([.3,.7,.95]),1.),fd2.gof(np.array([.3,.7,.95]),2.)); y=np.array([.3,.7,.95]);e=1e-6
for p in (1.,2.):
  dl=(np.log(fd2.Rof(y+e,p))-np.log(fd2.Rof(y-e,p)))/2/e; print(1/dl-fd2.gof(y,p)[0],(fd2.gof(y+e,p)[0]-fd2.gof(y-e,p)[0])/2/e-fd2.gof(y,p)[1])
b=Br.load('sol/N4r_a6.3_k003.pkl','t','q'); print(NN,b.g.q/2,b.g.pw,getattr(b,'oldmap',0)); r=b.g.solve(b.U,b.lam(),verb=1); print(abs(r[0]-b.U).max())
