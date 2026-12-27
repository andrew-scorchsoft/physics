from track import *
np.set_printoptions(linewidth=220,precision=2)
def show(g,U):
    _,d=g.F(U); x=np.abs(d['xi2']).reshape(g.ny-1,g.nt); print('R rows, xi2 (cols c=+1 ... -1)'); 
    for i in range(0,g.ny-1,max(1,g.ny//14)): print('%.3f'%g.R[i],x[i,::max(1,g.nt//8)])
    print(fmt(g.info(U)))
g,U=load('s675_seed.pkl'); g.set(T=g.p['T']); show(g,U); 
for nt,ny,ep in ((28,52,.6),(20,76,.6),(20,52,1.)):
    Ur=g.Ur; h,V=rechart(g,U,nt=nt,ny=ny,ep=ep); 
    gg=HN.__new__(HN); _,Vr=rechart(g,np.where(np.arange(7)>4,U,Ur),nt=nt,ny=ny,ep=ep); h.setref(Vr); h.set(T=g.p['T']); r=h.newton(V,verb=0,itmax=8); print(nt,ny,ep, r is not None); 
    if r is not None: show(h,r)
