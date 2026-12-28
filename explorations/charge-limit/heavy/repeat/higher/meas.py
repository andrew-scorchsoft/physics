from thr import *
from scipy.interpolate import make_interp_spline
import warnings; warnings.filterwarnings('ignore')
def meas(f,lev=(1.,3.)):
    """gauge independent numbers: bottom of -g_tt, fields there, level surfaces sqrt(-gtt)=e^lev*bottom, and the r=0 boundary charge density"""
    P,u,a,q2,z=load(f); d=P.diag(u,q2); N=-d['gtt'][:-1]; W=(P.X+1j*P.Y).reshape(P.nR,P.nc)[:-1]; zt=P.z0*(1+W)/(1-W); V=lg.legvander(P.y,P.nc-1); iV=np.linalg.inv(V); cc=np.r_[-1.,np.tanh(P.mk*np.linspace(-.999,.999,161))/np.tanh(P.mk),1.]; Vf=lg.legvander(np.arctanh(np.clip(cc,-1,1)*np.tanh(P.mk))/P.mk,P.nc-1)@iV
    # work with ln N; sqrt(N) minimum on the axis
    lN=np.log(N)@Vf.T; i,j=np.unravel_index(lN.argmin(),lN.shape); 
    nk=max(9,int(np.searchsorted(P.R,3*P.eps))); x=np.r_[-P.R[:nk][::-1],P.R[:nk]]; y=np.r_[lN[:nk,0][::-1],lN[:nk,-1]]; yy=make_interp_spline(np.arcsinh(x/P.eps),y,k=7); t=np.linspace(np.arcsinh(x[0]/P.eps),np.arcsinh(x[-1]/P.eps),4001); m=yy(t).argmin(); xm=P.eps*np.sinh(t[m]); lb=yy(t)[m]
    ax=lambda k:float(make_interp_spline(np.arcsinh(x/P.eps),np.r_[(k[:nk]@Vf[0])[::-1],k[:nk]@Vf[-1]],k=7)(t[m]))
    p2=q2*d['A'][:-1]**2/N; E2=-d['F2'][:-1]/2; ph=np.abs(d['phi'][:-1])
    o=dict(f=f,a=a,q=np.sqrt(q2)/P.Dl,red=np.exp(lb/2),phi0=ax(ph),E20=ax(E2),p20=ax(p2),K0=ax(d['K'][:-1]),Kmax=d['K'][:-1].max(),phimax=ph.max(),xi2=np.abs(d['xi2'][:-1]).max(),zb=P.z0*(1+xm)/(1-xm),nc=P.nc,nR=P.nR)
    k=np.unravel_index(d['K'][:-1].argmax(),N.shape); o['Kz'],o['Kr']=zt[k].real,abs(zt[k].imag)
    k=np.unravel_index(E2.argmax(),N.shape); o['E2m'],o['Ez'],o['Er']=E2[k],zt[k].real,abs(zt[k].imag)
    Ax=(1+P.R)*(u[...,5]@Vf[0]); o['rho']=2*(P.D1[-1]@Ax)/P.z0/a**2; o['p2max']=p2.max()
    # shapes: polar components in (R, angle th): gRR, gTT, gpp
    X,Y=P.X.reshape(P.nR,P.nc)[:-1],P.Y.reshape(P.nR,P.nc)[:-1]; R=P.R[:-1]; c,s=P.c,P.sg; g1,g12,g2=[d[k][:-1] for k in ('gss','gsw','gww')]
    gR=g1*c*c+2*g12*c*s+g2*s*s; gT=(g1*s*s-2*g12*c*s+g2*c*c)*R[:,None]**2; gX=(g1-g2)*(-c*s)+g12*(c*c-s*s); gX=gX*R[:,None]; 
    th=np.arccos(cc)[::-1]; F=lambda G:make_interp_spline(np.arcsinh(R/P.eps),(G@Vf.T)[:,::-1],k=5); Fz=F(np.log(N*(zt.real/o['zb'])**2)); Fp=F(ph); LR,LT,LX,LP=F(np.log(gR)),F(np.log(gT/R[:,None]**2)),F(gX/R[:,None]),F(np.log(d['gpp'][:-1]/Y**2))
    dg=None; tt=np.linspace(np.arcsinh(R[0]/P.eps),np.arcsinh(R[-1]/P.eps),3000); 
    for l in lev+('phi','L'):
        LL,lv=(Fz(tt),lb+2*l) if l not in ('phi','L') else (-Fp(tt),-ph.max()/2) if l=='phi' else (Fz(tt),2*np.log(.1/o['zb']))
        Rl=np.empty(len(th))
        for j in range(len(th)): n=np.nonzero(LL[:,j]>lv)[0]; n=n[n>0]; n0=n[0] if len(n) else len(tt)-1; Rl[j]=P.eps*np.sinh(tt[n0-1]+(tt[n0]-tt[n0-1])*(lv-LL[n0-1,j])/(LL[n0,j]-LL[n0-1,j]))
        Tl=np.arcsinh(Rl/P.eps); dg=lambda S,t:np.array([S(t[j])[j] for j in range(len(th))]); dR=np.gradient(Rl,th); ds=np.sqrt(np.maximum(np.exp(dg(LR,Tl))*dR**2+2*dg(LX,Tl)*Rl*dR+np.exp(dg(LT,Tl))*Rl**2,0)); rho=Rl*np.sin(th)*np.exp(.5*dg(LP,Tl)); tz=lambda y,x:float(((y[1:]+y[:-1])/2*np.diff(x)).sum()); A=tz(rho*ds,th)/2; pol=tz(ds,th)/np.pi; je=rho.argmax()
        def prop(j):  # proper distance from R=0 along direction j
            t0=np.linspace(0,Tl[j],200); return tz(np.exp(.5*LR(np.maximum(t0,tt[0]))[:,j])*P.eps*np.cosh(t0),t0)
        je2=np.abs(th-np.pi/2).argmin(); o['s%s'%l]=dict(rA=np.sqrt(A),eq=rho[je],pol=pol,thick=prop(0)+prop(len(th)-1),wide=2*prop(je2),zlo=P.z0*(1-Rl[-1])/(1+Rl[-1]),zhi=P.z0*(1+Rl[0])/(1-Rl[0]))
    return o
if __name__=='__main__':
    for f in sys.argv[1:]:
        o=meas(f); print('%-18s a %.4f q %.3f redshift %.3e phi0 %.5f phimax %.5f E2(0) %.4f q2A2/h(0) %.3f K0 %.2f | Kmax %.2f at z %.3f r %.3f | E2max %.4f at z %.3f r %.3f | rho/a2 %.5f p2max %.3f | zb %.4f xi2 %.0e'%tuple(o[k] for k in 'f a q red phi0 phimax E20 p20 K0 Kmax Kz Kr E2m Ez Er rho p2max zb xi2'.split()))
        for l in ('s1.0','s3.0','sphi'): s=o[l]; print('     e^%s surface: area radius %.4f equator/area %.4f pole/area %.4f | z %.3f-%.3f'%(l[1:],s['rA'],s['eq']/s['rA'],s['pol']/s['rA'],s['zlo'],s['zhi']),flush=True)
