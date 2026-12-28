# bare n=2 solution at a=2.5 on several grids: does the slow fall-off (mu ~ a/r^2) hurt near the horizon?
from light import *; from bare import part
d=pickle.load(open('bare_B_n2_a2.5000.pkl','rb')); prof=lambda R:1/(1+R*R); a=2.5
g0=G3(d['nt'],d['y'],2,2.,d['al'],prof=prof); g0.setref(d.get('Ur'))
def far(g,U):   # invariants far out: sqrt(-gtt)*local field ratio on the axis at fixed ratio, plus K near the horizon
    _,dd=g.F(U,a); K=np.concatenate([np.full((g.ny-2,1),24.),kret(dd).reshape(g.ny-2,g.nt-1)],1)@g.wax; R=g.R[1:-1]; return [float(np.interp(np.log(x),np.log(R),K)) for x in (3,10,30,100,300)]
for ny,nt,end,al in ((121,32,1,d['al']),(121,32,3,d['al']),(161,32,3,d['al']),(161,40,6,d['al']),(110,36,3,d['al'])):
    if ny==121 and end==1: g=g0; U=d['U']
    else: g=G3(nt,ygrid(ny,.75,.25,1.,end=end),2,2.,al,prof=prof); g.setref(regrid(g0,g0.Ur,g)); U=regrid(g0,d['U'],g)
    r=g.newton(U,a); U=r[0]; x=g.diag(U,a) if hasattr(g,'diag') else {}; p=part(g,U)
    print(ny,nt,end,'last nodes 1-y',np.round(1-g.y[-4:-1],5),'part %.7f at %.4f'%(p[0],p[1]),'K',np.round(far(g,U),5),'Kmax',x.get('Kmax'),'xi2',x.get('xi2'),flush=True)
