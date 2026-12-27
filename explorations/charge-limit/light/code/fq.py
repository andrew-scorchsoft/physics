# fq.py foldfile name : edge field fixed, from the fold follow the high-scalar sheet in q
import light; from light import *; from search import *
f,name=sys.argv[1:3]; b=Br.load(f,name,'q'); b.name=name; b.cur=None; b.tangent(); up(b); b.rec('start'); 
print(run(b,h=1.,hmax=3.,nmax=30,tmax=float(os.environ.get('TM','1500')),stop=lambda b:b.d['Kmax']>float(os.environ.get('KST','2e6')) or b.d['rq']<.98,ny=NY,nt=NT))
