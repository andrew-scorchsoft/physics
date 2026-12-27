# published route (1412.1830): delta=1, g=reference, A=0 -> raise a -> lower delta
from hov import *; import time
rh,z0,a1=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); ny,nt=int(sys.argv[4]),int(sys.argv[5]); name=sys.argv[6]; ep=float(sys.argv[7]) if len(sys.argv)>7 else .25
g=HB(nt,ygr(ny),6,6.,rh,z0,ep=ep); U=g.ads(); g.dl=0; R,_=g.F(U,0.); g.R0=R.copy(); print('ref res',np.abs(R).max((0,1)),flush=True)
t0=time.time(); 
def path(U,fa,fd,p0,p1,st):  # parameter p from p0 to p1
    p=p0; Up=None; pp=None
    while p<p1-1e-12 and st>2e-4:
        n=min(p1,p+st); a=fa(n); g.dl=fd(n); G=U.copy() if Up is None else U+(U-Up)*(n-p)/(p-pp); G[-1]=g.dbc(a)[-1]
        r=g.newton(G,a,itmax=8,cap=3.) if G[...,[0,1,2,4]].min()>0 else None
        if r is None or r[0][...,[0,1,2,4]].min()<=0: st/=2.5; print('  fail',n,flush=True); continue
        Up,pp,U,p=U,p,r[0],n; st*=1.35; i=g.info(U,a); print('p %.4f a %.3f dl %.3f'%(p,a,g.dl),'xi2 %.1e K %.4g rh %.4f'%(i['xi2'],i['Kmax'],i['rh']),['%.3f..%.3f'%x for x in i['H']],'t %.0f'%(time.time()-t0),flush=True)
    return U,p
U,p=path(U,lambda p:p*a1,lambda p:1.,0,1,.1)
if p>.999: U,p=path(U,lambda p:a1,lambda p:1-p,0,1,.05)
if p>.999: pickle.dump(dict(U=U,a=a1,rh=rh,z0=z0,ep=ep,y=g.y,nt=nt,De=6,q=6.),open(name+'.pkl','wb'))
