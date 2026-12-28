from dt import *
import sys
def rings(P,u,q2):
    d=P.diag(u,q2); N,_=lapse2(P,u,q2); X,Y=P.X.reshape(P.nR,P.nc),P.Y.reshape(P.nR,P.nc); gt=(d['gss']*Y**2-2*d['gsw']*X*Y+d['gww']*X**2); th=np.sqrt(np.maximum(gt*d['gpp'],0))/P.sg[None]; A=th@P.wt/2; rA=np.sqrt(A)
    # polar circumference (pole to pole length) and equatorial circle: constant for a round sphere
    xg,wg=lg.leggauss(200); tg=np.pi*(xg+1)/2; V=lg.legvander(np.arctanh(np.cos(tg)*np.tanh(P.mk))/P.mk,P.nc-1)@np.linalg.inv(lg.legvander(P.y,P.nc-1)); pol=np.sqrt(np.maximum(gt,0))@V.T@wg/2; eq=(np.sqrt(d['gpp'])/P.sg[None]@V.T*np.sin(tg)[None]).max(1)
    F=-d['F2']; w=th*P.wt; w/=w.sum(1,keepdims=True); Fm=(F*w).sum(1); Fs=np.sqrt(((F-Fm[:,None])**2*w).sum(1)); lap=np.exp(.5*(np.log(N)*w[:-1]).sum(1)); lsp=np.sqrt(N).max(1)/np.sqrt(N).min(1)-1
    return dict(R=P.R[:-1],lap=lap,rA=rA[:-1],pol=pol[:-1],eq=eq[:-1],F=Fm[:-1],Fs=Fs[:-1],phi=np.abs(d['phi'][:-1]).max(1),lsp=lsp,K=(d['K']*w).sum(1)[:-1],Ks=d['K'][:-1].std(1))
def rstar(Dl,q2):
    """radius above which the scalar is stable in AdS2 x S2: 1/4+[m2(6+x)-q2(3+x)]/(6+x)^2=0, x=1/r^2"""
    m2=Dl*(Dl-3); c=np.roots([1.,12+4*(m2-q2),36+4*(6*m2-3*q2)]); c=c[np.isreal(c)].real; c=c[c>0]; return 1/np.sqrt(c.min()) if len(c) else np.inf
def nu2(Dl,q2,r): x=1/r**2; return .25+(Dl*(Dl-3)*(6+x)-q2*(3+x))/(6+x)**2
def flat(f):
    from scipy.interpolate import make_interp_spline
    P,u,a,q2,z=load(f); g=rings(P,u,q2); L=np.log(g['lap']); k=int(np.argmax(g['rA']>.25*.7)); k=max(k,int(np.nonzero(np.diff(L)<=0)[0].max())+1 if (np.diff(L)<=0).any() else 0); e=len(L)-4; sp=make_interp_spline(L[k:e],g['rA'][k:e],k=5); x=np.linspace(L[k],min(L[e-1],np.log(.3)),6001); s=sp(x,1); i0=np.argmin(np.where((sp(x)>.3)&(x>L[k]+1),s,9)); lf=x[i0]; r=float(sp(lf)); I=lambda n:float(np.interp(lf,L,g[n])); n=(np.abs(sp(x)/r-1)<.01); j=i0
    lo=i0
    while lo>0 and n[lo]: lo-=1
    hi=i0
    while hi<len(x)-1 and n[hi]: hi+=1
    return dict(f=f,a=a,q=np.sqrt(q2)/P.Dl,Dl=P.Dl,nc=P.nc,nR=P.nR,lmin=float(g['lap'].min()),lf=np.exp(lf),r=r,slope=float(s[i0])/r,w1=x[hi]-x[lo],pol=I('pol')/r,eq=I('eq')/r,F=I('F'),sF=I('Fs'),phi=I('phi'),rs=rstar(P.Dl,q2),nu2=nu2(P.Dl,q2,r))
if __name__=='__main__':
    for f in sys.argv[1:]:
        try: g=flat(f)
        except Exception as e: print(f,'fail',e); continue
        print('%-20s D%g q%.3f nc%d a %.5f lmin %.1e | r %.5f at lap %.1e dlnr/dlnlap %.1e width(1%%) %.1f | pole-to-pole %.4f equator %.4f | F2 %.4f(%.4f) rF %.4f sF %.3f phi %.1e | r* %.4f nu2 %+.4f'%(g['f'],g['Dl'],g['q'],g['nc'],g['a'],g['lmin'],g['r'],g['lf'],g['slope'],g['w1'],g['pol'],g['eq'],g['F'],6+2/g['r']**2,np.sqrt(2/max(g['F']-6,1e-9)),g['sF'],g['phi'],g['rs'],g['nu2']),flush=True)
