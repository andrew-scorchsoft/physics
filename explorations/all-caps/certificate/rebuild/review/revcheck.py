# independent test of the other certificate's hand steps: integrate its (V,Y,Xi,C,eta) system and compare c=a q U eta/(om nu F) with my (16), and t with atan(NK/D)
from num import *
def cond(phi,s,R,V,Y,Xi,C):
    th=s*phi; Z=1-phi+phi*Y; w1=Z+th*Y; A1=V+th*Y; thR=th*R; d=1-2*thR*V;E=1/d;q=np.sqrt(d);iq=1/q
    A1E=A1*E;g1=R*A1E;G=phi*g1;g=s*G;w1E=w1*E;wE=thR*w1E;nu=A1*iq;n=thR*nu;a=q+n;U=Z-V;D=Xi-G
    N1=(2*th*Y/nu+n-2*a)*iq;wn=w1E/nu;NK=D*N1+a*Xi*wn;A=1+2*thR*th*Y;n2=n*n;N2=NK*NK;DN=D*NK;D2=D*D
    F=A*N2+(1-2*n2)*DN+2*D2;rn=R*nu*nu;om=1-thR*C
    Ra=(4*D2-2*a*a*N2-4*n2*DN)/a-n*F/a**2+2*n*N2
    sig=iq*(nu*Ra*om*iq/U+phi*rn*F*C/a/U**2)
    lam=2*(3-g-wE-Xi)+2*A/a*iq*(N1+a*wn)+(1-2*n2)/a*iq-1-D
    be=2*Y+rn;b=thR*th*be;T=2*be*D2+2*rn*(1-b)*DN-N2*(a*a*be-4*a*a*rn+2*rn*n2)
    f=[Z-3*V,-w1*g1,Xi*(phi*g1-th*(g1+R*w1E)-Xi+3)-phi*(th*g1*g1+2*(g1+R*V*E)),(V+w1+th*Y)*E*om-Xi*C-2*C]
    return f,lam,sig,a*q*U/(om*nu*F),NK,D,T,om,F
for s,phi in [(1e-4,.9),(.1,.3),(1/3,.8),(.6,.95),(1,.2),(1,.7),(1,.97)]:
    def rh(x,u):
        R=np.exp(2*x); f,l,sg,*_=cond(phi,s,R,*u[:4]); return f+[l*u[4]+sg]
    th=s*phi; x0=-9; R=np.exp(2*x0); u=[1/3,1,3,(4/3+2*th)/5]; _,l,sg,*_=cond(phi,s,R,*u)
    ev=lambda x,u:min(u[1],u[2]); ev.terminal=True
    r=solve_ivp(rh,(x0,6),u+[-sg/l],rtol=1e-11,atol=1e-13,method='LSODA',events=ev)
    # mine: rho_s=phi*R -> x shift .5 ln phi
    sh=.5*np.log(phi); m=solve_ivp(rhs,(x0+sh,r.t[-1]+sh),[1/3,phi,np.pi/4,0,.5],args=(s,phi),rtol=1e-11,atol=1e-13,method='LSODA',t_eval=np.clip(r.t+sh,x0+sh,r.t[-1]+sh))
    R=np.exp(2*r.t); f,l,sg,fac,NK,D,T,om,F=cond(phi,s,R,*r.y[:4]); c=fac*r.y[4]; k=r.t>-4
    dt=np.angle(np.exp(2j*(np.arctan2(NK,D)-m.y[2])))/2
    # T and Lemma 10
    print('s=%g phi=%g max|dc|/c=%.1e max|dt|=%.1e min eta=%.3g om>=%.3f minF=%.3g end Y=%.3g Xi=%.3g'%(s,phi,np.abs(c/m.y[4]-1)[k].max(),np.abs(dt[k]).max(),r.y[4].min(),om.min(),F.min(),r.y[1,-1],r.y[2,-1]))
