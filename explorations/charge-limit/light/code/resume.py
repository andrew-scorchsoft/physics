# resume.py file newname mode h hmax Kst tm sgn(lam)
from light import *
f,name,mode,h,hmax,Kst,tm,sg=sys.argv[1:9]; NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',34)); b=Br.load(f,name,mode); b.tangent()
if b.tan[1]*float(sg)<0: b.tan=(-b.tan[0],-b.tan[1])
from remap import orth,shear
print(shear(b),orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT,True)); b.rec('start'); amax=float(os.environ.get('AMAX','20')); amin=float(os.environ.get('AMIN','0'))
print(run(b,h=float(h),hmax=float(hmax),tmax=float(tm),stop=lambda b:b.d['Kmax']>float(Kst) or b.a>amax or b.a<amin,ny=NY,nt=NT))
