# qdown.py a0 [rq_start] : take the nearest saved q_W-branch solution, move to a=a0, lower q through the edge
from light import *; import glob
a0=float(sys.argv[1]); src=sys.argv[2] if len(sys.argv)>2 else 'w100'; name=sys.argv[3] if len(sys.argv)>3 else 'q_a%g'%a0; Kst=float(sys.argv[4]) if len(sys.argv)>4 else 3e5; tm=float(sys.argv[5]) if len(sys.argv)>5 else 4000
L=[(json.loads(l)) for l in open(src+'.jl')]; L=[d for d in L if os.path.exists('sol/%s_k%03d.pkl'%(src,d['k']))]; k=min(L,key=lambda d:abs(d['a']-a0))['k']
b=Br.load('sol/%s_k%03d.pkl'%(src,k),name); b.name=name
while abs(b.a-a0)>1e-12:   # natural steps in a
    a1=b.a+np.clip(a0-b.a,-.3,.3); R,X=b.g.lin(b.U,b.a); r=b.g.solve(b.U+(a1-b.a)*X[1],a1)
    if r is None: print('move failed',b.a,a1); a1=b.a+(a1-b.a)/3; r=b.g.solve(b.U,a1); assert r is not None
    b.U,b.a=r
b.g.a0=b.a=a0; b.g.mode='q'; b.k=0; b.tangent()
if b.tan[1]>0: b.tan=(-b.tan[0],-b.tan[1])
NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',34))
from remap import orth,shear
print(shear(b),orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT,True)); b.rec('start')
cnt=[0]
def stop(b):
    cnt[0]+= b.tan[1]>0
    return b.d['Kmax']>Kst or cnt[0]>=int(os.environ.get("CNT","1")) or b.d['rq']<.85
print(run(b,h=2.,hmax=3.5,nmax=80,tmax=tm,stop=stop,ny=NY,nt=NT))
