# ladder in a at q_W on a plain grid
import sys;sys.path.insert(0,'code')
from sol import *
Nx,Ny=int(sys.argv[1]),int(sys.argv[2]);f=float(sys.argv[3]) if len(sys.argv)>3 else 1.;from ev import evalu
u0,q0,a0,sp=load('gq85_q1.0');g0=mk(*sp);g=mk(Nx,Ny);p=Prob(g,1);t0=time.time();H=[];u=interp(g0,u0,g);a=8.5;st=.1;os.makedirs(BASE+'/fam',exist_ok=True)
while a<=10.4001:
    gs=u if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((a-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,2*f,a,tol=1e-5,maxit=12)
    if ok and np.abs(v[6]).max()>1:
        R,K,x2=g.resid(v,2*f,a,True);r=evalu(v,2*f,(Nx,Ny,None,None));H=(H+[(a,v)])[-2:]
        np.savez(f'{BASE}/fam/lad{Nx}x{Ny}_{a:.3f}.npz',u=v,q=2*f,a=a,spec=np.array([Nx,Ny,None,None],dtype=object),ur=g.ur)
        print(f'lad{Nx}x{Ny} a {a:.3f} O2 {r["O2"]:.5f} true {r["Ktx"]:.1f} gridmaxK {K.max():.1f} left150 {r["L150"]:.1f} xi2 {np.abs(x2).max():.1e} its {len(p.hist)} t{time.time()-t0:.0f}',flush=True);a=round(a+st,4)
    else:
        print('  fail',a,[float('%.1e'%h[1]) for h in p.hist][-5:],flush=True);a=round(a-st,4);st/=2
        if st<.02: break
        a=round(a+st,4)
