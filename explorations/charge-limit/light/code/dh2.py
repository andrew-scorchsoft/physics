# dh2.py src rq De1 name [a1] : move a solution to charge ratio rq, then to Delta=De1 (non-integer values are stepping stones), then to amplitude a1
import light; from light import *; from remap import orth,shear
f,rq1,D1,name=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',42)); b=Br.load(f,name,'a'); b.name=name
def grid():
    b.tan=None; ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT); b.reref() if not ok else None
def go(rq,D,a,dD=.25,dq=.01,da=.1):
    fr=1.
    while abs(b.g.De-D)+abs(b.g.q/b.g.De-rq)+abs(b.a-a)>1e-10:
        g=b.g; c=lambda x,y,d:x+np.clip(y-x,-d*fr,d*fr); D2=c(g.De,D,dD); r2=c(g.q/g.De,rq,dq); a2=c(b.a,a,da)
        h=G(g.nt,g.y,D2,r2*D2,g.al,prof=g.prof); h.setmu(light.NN); h.par=g.par; h.mode='a'; h.a0=g.a0; h.setref(g.Ur); V=b.U.copy(); V[:,0]=h.dbc(a2)[:,0]; r=h.solve(V,a2,itmax=14)
        if r is None or r[0][...,LG].min()<=0: fr/=2; print('smaller step',fr,flush=True); assert fr>.03; continue
        b.g=h; b.U=r[0]; b.a=a2; grid(); fr=min(1.,fr*1.5); b.rec('De %.3f'%D2)
go(rq1,b.g.De,b.a); go(rq1,D1,b.a)
if len(sys.argv)>5: go(rq1,D1,float(sys.argv[5]))
b.tangent(); b.save('k000')
