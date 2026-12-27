# afix.py file rq name dir [tmax] : bring a saved solution to charge rq at its own a, then continue in a in direction dir
from light import *
f,rq,name,sg=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(sys.argv[4]); tm=float(sys.argv[5]) if len(sys.argv)>5 else 3000
NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',34)); CNT=int(os.environ.get('CNT','2')); AMAX=float(os.environ.get('AMAX','30')); AMIN=float(os.environ.get('AMIN','6')); KST=float(os.environ.get('KST','3e5')); H=float(os.environ.get('H','2'))
b=Br.load(f,name,'q'); fitgrid(b,NY,NT,True); st=float(os.environ.get('DQ','.02'))
while abs(b.g.q/2-rq)>1e-12:
    q0=b.g.q/2; q1=q0+np.clip(rq-q0,-st,st); R,X=b.g.lin(b.U,b.a); r=b.g.solve(b.U+(q1-q0)*SQ*X[1],q1*SQ); assert r is not None,('q move',q0,q1); b.U=r[0]; b.g.q=q1*2; b.reref()
b.g.mode='a'; b.k=0; b.tan=None; b.tangent()
if b.tan[1]*sg<0: b.tan=(-b.tan[0],-b.tan[1])
from remap import orth,shear
print(shear(b),orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT,True)); d0=b.rec('start'); d0=tune(b) if d0['xi2b']>XB else d0; b.save('k000'); cnt=[0]
def stop(b):
    cnt[0]+=b.tan[1]*sg<0; return cnt[0]>=CNT or b.d['Kmax']>KST or not AMIN<b.a<AMAX
print(run(b,h=H,hmax=float(os.environ.get('HM','12')),nmax=80,tmax=tm,stop=stop,ny=NY,nt=NT))
