# bare6.py src name amax : switch the scalar off and follow the hairless branch in amplitude through its own fold (q then plays no part)
from light import *
b=Br.load(sys.argv[1],sys.argv[2],'a'); b.name=sys.argv[2]; V=b.U.copy(); V[...,6]=0; a=b.a+.006
r=b.g.solve(V,a,itmax=15); assert r is not None; b.U=r[0]; b.a=a; b.U[...,6]=0; b.tan=None; b.cur=None; b.g.setref(b.U) if False else None; b.tangent()
if b.tan[1]<0: b.tan=(-b.tan[0],-b.tan[1])
b.rec('bare start'); c=[0]
def stop(b): c[0]+=b.tan[1]<0; return c[0]>=4 or b.a>float(sys.argv[3])
print(run(b,h=2.,hmax=10.,nmax=40,tmax=1200,stop=stop,ny=int(os.environ['NY']),nt=int(os.environ['NT'])))
