# Method 1: root of eps*Phi(s)=1 from exact rhat (tau<13) + pole tail; A,B constants; quasi-mode
from ser import *; from scipy.special import kv,k1; from scipy.optimize import brentq
ctx.prec=300
def fb(K,x):
    a,F=coeffs(K); V=np.pi*x**4/24; s=0; t=np.ones_like(V)
    for k,c in enumerate(a):
        if k: t=t*V/k
        s=s+float(c.p)/float(c.q)*t
    return s*np.exp(-V)/(float(F.p)/float(F.q))
def load(K,verbose=False):
    d=np.load(f'r{K}.npz'); x,w,r=d['x'],d['w'],d['r']; T=float(d['T'])
    m=x<6; X,W,f=x[m],w[m],fb(K,x[m])
    fh=lambda s:4*np.pi/s*np.sum(W*X**2*f*kv(1,s*X))
    # Newton for complex pole Re s<0
    best=set(); 
    for re in np.arange(-1.2,0.1,.15):
        for im in np.arange(.3,6,.3):
            s=re+1j*im
            for _ in range(40):
                e=1e-6; F=fh(s)-1; dF=(fh(s+e)-fh(s-e))/(2*e); st=F/dF
                if abs(st)>.3: st*=.3/abs(st)
                s=s-st
                if abs(st)<1e-13: break
            if abs(fh(s)-1)<1e-9 and s.imag>0.05 and abs(s)>.1: best.add((round(s.real,8),round(s.imag,8)))
    poles=sorted(best,key=lambda z:-z[0])[:3]
    s0=complex(*poles[0]); e=1e-5
    dF=(fh(s0+e)-fh(s0-e))/(2*e)
    # 1/(1-f) ~ -1/(dF (s-s0)) = -(2 s0/dF)/(s^2-s0^2)
    # c: 1-f^ = -c s^2 ; tail coefficient of tau^-6
    s=.05; c=np.nan
    m7=np.sum(W*X**7*f); m5l=np.sum(W*X**5*np.log(X)*f)
    c=4*np.pi*m5l/16           # f^ = 1 + c s^2 (M1=M3=M5=0): coefficient z^2/16 ln z
    qq=np.pi*m7/(96*c); tc=8*qq**2/(np.pi*c)
    # fit pole + tail to check
    y=np.array([]) 
    res=-(2*s0/dF)
    def tail(t):
        # inverse of 1/(s^2-m^2), Re m<0 branch: decaying part. = Re-part of  (-m) K1(-m t)*(+-i)/(4 pi^2 t)*...
        z=-s0*t
        base=s0*(-1)*kv(1,z)/t
        return base
    sel=x>9; B=np.array([tail(x[sel]).real,tail(x[sel]).imag,x[sel]**-6.]).T
    co,*_=np.linalg.lstsq(B,r[sel],rcond=None); err=np.abs(B@co-r[sel]).max()
    if verbose:
        print('K',K,'poles',poles,'c',c,'predicted tau^-6 coef',tc,'fit',co,'max resid',err)
        # predicted residue coefficient: m I1(m t)/(4 pi t)-> growing part m/(4 pi t) * (1/pi) * (+-i) K1(-m t)
        pred=res*1j/(4*np.pi**2)*np.array([1]) ; print('predicted pole coef (2Re of c*base)',2*pred, )
    g,wg=np.polynomial.legendre.leggauss(12); n=1200; h=.25
    xt=np.concatenate([T+(i+.5+.5*g)*h for i in range(n)]); wt=np.tile(wg*h/2,n)
    def model(t):   # two leading poles with exact residues + tau^-6 tail (no fitting)
        v=0*t
        for p in poles[:2]:
            p=complex(*p); d=(fh(p+e)-fh(p-e))/(2*e); cc=1j*(-2*p/d)/(4*np.pi**2)
            v=v+2*(cc*(-p)*kv(1,-p*t)/t).real*(-1)
        return v
    mt=lambda t: model(t)
    dv=[np.abs(sg*mt(x[sel])-r[sel]).max() for sg in (1,-1)]; sg=1 if dv[0]<dv[1] else -1
    if verbose:
        for lo in (9,11,12.5):
            q_=(x>lo); print('   resid*tau^6 beyond',lo, ((r-sg*mt(x))*x**6)[q_][::40])
    rt=sg*mt(xt)+tc*xt**-6.
    return np.r_[x,xt],np.r_[w,wt],np.r_[r,rt],T
def Phi(s,x,w,R2): return 4*np.pi/s*np.sum(w*x**2*R2*k1(s*x))
def solve(eps,x,w,R2): return brentq(lambda s:eps*Phi(s,x,w,R2)-1,1e-3,20,xtol=1e-14)
if __name__=='__main__':
    for K in (5,7):
        x,w,r,T=load(K,True); R2=r*r
        A=np.sum(w*x*R2); At=np.sum((w*x*R2)[x>T]); B=np.sum(w*x**3*R2); B1=np.sum(w*x**3*R2*np.log(x))
        print(' A=%.8f (tail>13: %.2e) B=%.7f B1=%.7f  c0=sqrt(pi A)=%.7f'%(A,At,B,B1,np.sqrt(np.pi*A)))
        ge=np.euler_gamma
        for eps in (.0001,.001,.01,.03,.1,.3,1):
            s=solve(eps,x,w,R2); s0=np.sqrt(4*np.pi*eps*A)
            nx=s0/2*(1+np.pi*eps*(B*np.log(s0/2)+B1+(ge-.5)*B))
            print('  eps %-7g s*=%.8f rms rate=%.7f  leading %.6f  next %.6f'%(eps,s,s/2,s0/2,nx))
