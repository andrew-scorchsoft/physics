from sheets import *
from scipy.optimize import brentq
def linstar(h,k,s0=1e-3): # linear EoS star central log-enthalpy h, eps0=1; returns C, X_T, zs and track; forward in x
    a=1+k; b0=1.0 # w=w0 exp(a h), w0=eps0, p=(w-1)/(a)... p=(w-1)s/(1+s)
    s=1/k; wc=np.exp(a*h); p=(wc-1)*s/(1+s); e=wc-p
    r=s0/np.sqrt(e+p); V=4*np.pi/3*e*r*r; q=4*np.pi*r*r
    F=lambda x,u: f_(*u,k)
    ev=lambda x,u:u[1]; ev.terminal=True; ev.direction=-1
    q0=q; # include order r^2 corrections for y,z
    g=(V+q*p); y0=q*(p-(e+p)*g/2); z0=q*(e-(e+p)*g*k/2)
    S=solve_ivp(F,(np.log(r),30),[V,y0,z0,3*s],method='DOP853',rtol=1e-11,atol=1e-15,events=ev,dense_output=True)
    return S
if __name__=='__main__':
    s=float(sys.argv[1]);k=1/s
    fz=lambda h:linstar(h,k).y[3,-1]
    hs=brentq(fz,.3,1. if s==1 else .55,xtol=1e-12); S=linstar(hs,k); u=S.y[:,-1]; C0=u[0]; zs=u[2]
    print('s',s,'h_c*',hs,'C*',C0,'zs*',zs,'X_T',u[3])
    for z1 in np.linspace(zs-.1,min(zs+.2,3*C0),13):
        t,U,SA,SB,ev=sheet(C0,z1,k,rtol=1e-11,xmax=5); V,Y,Z,XX=U[:4];G=(V+Y)/(1-2*V)
        i=np.where((U[6]<0)&(t>.01))[0]
        n=np.where((Z>3*V)|(XX>np.maximum(3*s,G)))[0]; n=n[0]-1 if len(n) else len(t)-1
        i=i[0] if len(i) else -1
        pr=lambda j:'t %.2f v %.4f y %.4f z %.4f X %.3f g %.3f z/3v %.4f y/v %.3f'%(t[j],*U[:4,j],G[j],Z[j]/3/V[j],Y[j]/V[j])
        print('zs %.4f'%z1,'| dom end:',pr(n),'| first lam_z<0:',pr(i) if i>=0 and i<=n else '-')
