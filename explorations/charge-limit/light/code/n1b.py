# n1b.py a name : full n=1 solution at q_W from the quasi-static guess
from n1 import *
from scipy.interpolate import CubicSpline as CS
a,name=float(sys.argv[1]),sys.argv[2]; d=pickle.load(open('sol/n1rows.pkl','rb')); light.NN=1; NY=int(os.environ.get('NY',104))
g=mk(NY,d['nt'],d['al'],(.6,.3,.5),q=d['q']); T,H=d['T'],d['H']; ks=[0.]+sorted(T); A=np.array([g.ads()[-1]]+[T[k] for k in sorted(T)]); kh=sorted(H); B=np.array([H[k] for k in kh]); sT,sH=CS(ks,A),CS(kh,B)
al=a*g.mu; U=g.ads()
for i in range(g.ny):
    x=al[i]
    if x<.62: U[i]=sT(x)
    else: U[i]=sH(x)
    w=1/(1+np.exp(-(np.log(max(g.R[i],1e-9))-0.)/.4)) if i else 0.
U[-1]=rowsolve(g,a,sH(a)); U[:,0]=g.dbc(a)[:,0]; U[0]=g.dbc(a)[0]
r=g.solve(U,a,itmax=25,cap=.4,verb=1)
if r is None: sys.exit('failed')
b=Br(g,r[0],a,name); b.tangent(); b.rec('start'); print('irxi',g.irxi,'Phi at horizon',b.U[-1,:,6]@g.wax,'constraint at horizon row ok'); b.save('k000')
