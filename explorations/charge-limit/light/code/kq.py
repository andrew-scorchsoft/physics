# kq.py a0 : n=8, fixed a0; values of q/q_W on a list from 1.05 down to near the fold, with the curvature maximum interpolated on the axis
from light import *; from remap import orth,shear
a0=float(sys.argv[1]); src=sys.argv[2]; name=sys.argv[3]; NY,NT=int(os.environ.get('NY',110)),int(os.environ.get('NT',40))
def kax(b):
    g=b.g; _,d=g.F(b.U,b.a); K=kret(d).reshape(g.ny-2,g.nt-1); K=np.concatenate([np.full((g.ny-2,1),24.),K],1); k=np.log(K@g.wax); y=g.y[1:-1]; j=k.argmax(); from scipy.interpolate import CubicSpline as C
    t=np.linspace(y[j-3],y[j+3],2001); return float(np.exp(C(y,k)(t).max())),float(K.max())
b=Br.load(src,name); b.name=name
while abs(b.a-a0)>1e-12:
    a1=b.a+np.clip(a0-b.a,-.15,.15); R,X=b.g.lin(b.U,b.a); r=b.g.solve(b.U+(a1-b.a)*X[1],a1); assert r is not None; b.U,b.a=r
b.g.a0=b.a=a0; b.g.mode='q'; b.tangent()
def goto(b,q1):
    q0=b.g.q/2; b.tangent(); T=b.tan[0]/b.tan[1]; r=b.g.solve(pred(b.U,T,None,(q1-q0)*SQ),q1*SQ)
    if r is None: b.g.q=2*q0; return False
    b.U=r[0]; b.g.q=2*q1; return True
Q=[1.01,1.02,1.03,1.04,1.05]; 
for q in Q: print(q,goto(b,q)); b.reref()
Q=[1.05,1.04,1.03,1.02,1.01,1.0,.9975,.995,.9925,.99,.988,.986,.985,.984,.983,.9825,.9822,.9820,.9819]
print(orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT,True))
for q in Q:
    if not goto(b,q): print('fail',q); break
    ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT)
    if ok is None: b.reref()
    k=kax(b); d=b.rec('list'); print('KQ %.5f %.6g %.6g xi2 %.1e nodes %.1e'%(q,k[0],k[1],d['xi2b'],d['nodes']),flush=True); b.save('q%.4f'%q)
