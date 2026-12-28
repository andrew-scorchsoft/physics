# dhomo.py src De1 name : carry a solution at fixed q/q_W from its Delta to De1 (intermediate non-integer values are only stepping stones), a fixed
import light; from light import *; from remap import orth,shear
f,D1,name=sys.argv[1],float(sys.argv[2]),sys.argv[3]; NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',38)); b=Br.load(f,name,'a'); b.name=name; dD=.25
while b.g.De<D1-1e-9:
    g=b.g; rq=g.q/g.De; D=min(g.De+dD,D1); h=G(g.nt,g.y,D,rq*D,g.al,prof=g.prof); h.setmu(light.NN); h.par=g.par; h.mode='a'; h.a0=g.a0; h.setref(g.Ur); V=b.U.copy(); r=h.solve(V,b.a,itmax=14)
    if r is None: dD/=2; print('halve',dD); assert dD>.02; continue
    b.g=h; b.U=r[0]; b.tan=None; ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT); b.reref() if not ok else None; b.rec('De %.3f'%D)
b.tangent(); b.save('k000')
