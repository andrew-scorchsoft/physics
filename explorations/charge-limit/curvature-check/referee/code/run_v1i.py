import sys;sys.path.insert(0,'code')
import my,form
from my import *
D4=lambda *a,**k:form_eqs(*a,**{**dict(m2=4.,pw=4,nrm=1.),**k})
form_eqs=my.eqs;my.eqs=D4;form.eqs=D4
from form import sect,allK
def rep(g,u,q,a):
    y=np.linspace(.3,.9,1201);s=sect(g,u,q,y);o=allK(s,4,4,1.)
    print(f'v1 q/qW {q/4:.4f} a {a} O {u[6].reshape(g.nx,g.ny)[-1,0]:.4f}',{k:(round(float(v.max()),3),round(float(y[v.argmax()]),3)) for k,v in o.items()},flush=True)
Gr.dm=40.
if __name__=='__main__':
    g=Gr(18,24);z=np.load('em68.npz')['u'];u=interp(Gr(16,20),z,g)
    u,ok=g.newton(u,4.,6.8,nohair=True,vb=0,tol=1e-7);print(ok)
    for amp in(4.,7.,10.,14.,20.,30.):
        v=u.copy();v[6]=amp*(1-g.Y**2)**6
        v,ok=g.newton(v,4.,6.8,maxit=20,vb=0);print('amp',amp,ok,abs(v[6]).max(),flush=True)
        if ok and abs(v[6]).max()>1e-3: break
    u=v
    for a in(7.,7.3,7.6,7.9,8.2,8.5): u,ok=g.newton(u,4.,a,vb=0,tol=1e-7);print(ok,flush=True);rep(g,u,4.,a)
    h=Gr(20,44,(0.,.3),(.7,.2));u=interp(g,u,h);g=h
    for f in(1.,.97,.94,.92,.9,.88,.86,.85,.84):
        u,ok=g.newton(u,4*f,8.5,vb=0,tol=1e-7);
        if not ok: print('fail',f);break
        rep(g,u,4*f,8.5);np.savez(f'v1i_20_44_{f:.4f}.npz',u=u,q=4*f,a=8.5,s=sect(g,u,4*f,np.linspace(.3,.9,1921)),y=np.linspace(.3,.9,1921))
