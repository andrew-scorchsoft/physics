import warnings;warnings.filterwarnings('ignore')
from lib import *; import fem
from scipy.optimize import minimize_scalar
# exact isothermal constants via DOP853
L,_,_=fem.background([0],[9.],[1.],9.,1);S=L[0]['sol']
f=lambda h:-np.exp(S(h)[1]-S(h)[0]);g=lambda h:-np.exp(S(h)[1]-h/2)
a=minimize_scalar(f,bounds=(2.5,5),method='bounded',options=dict(xatol=1e-10));b=minimize_scalar(g,bounds=(2,3.5),method='bounded',options=dict(xatol=1e-10))
print('isothermal max m/r %.7f at h %.5f; max M sqrt(rho) %.7f at h %.5f, contrast %.4f, m/r there %.7f'%(-a.fun,a.x,-b.fun,b.x,np.exp(b.x),-f(b.x)))
rng=np.random.default_rng(8)
K=24;w=np.full(K,.12);iso=batch(np.zeros(K),w,np.ones(K),delta=.0025)[0]
for eps in(.3,.1,.03,.01,.003):
    n=1500;soft=rng.random((n,K))*(rng.random((n,K))<rng.choice([.05,.2,1],(n,1)));J=rng.random((n,K))*(rng.random((n,K))<rng.choice([0,.05,.2],(n,1)));J[:,0]=0
    soft[:,22:]*=1;c=1-eps*soft;J=eps*J
    # amplitude inside the critical radius only
    amp=((1-c)*w)[:,:20].sum(1)+J[:,:20].sum(1);ok=amp>1e-7
    for nm,kw in(('fast',{}),('slow',dict(slow=1)),('c_ad=1 slow',dict(slow=1,ca=np.ones_like(c)))):
        o=batch(J,np.tile(w,(n,1)),c,kw.get('ca'),slow=kw.get('slow',0),delta=.0025)
        print(eps,nm,'max(u-uBE) %.2e'%(o[ok,0]-iso[0]).max(),' least deficit/amplitude %.4f'%((iso[0]-o[ok,0])/amp[ok]).min(),' max(M-Mmax) %.2e'%(o[ok,3]-iso[3]).max())
# FEM on rebound and top examples
for J,dh,cb in (([0,.59513,1.46415],[1.45856,1.1608,.01],[1,1,1]),([0,.88543],[1.08544,6.],[1,1]),([0,.6931],[2.45,6],[1,1]),([0,4.6],[2.45,6],[1,1])):
    o,d=dump(J,dh,cb,delta=.0025);dd=d[d[:,4]>0];print(J,dh,'C: crit u %.6f h %.5f'%(o[6],o[7]),' u track max',round(o[0],5),end=' ')
    h=o[7];print('FEM crit',fem.crit(J,dh,cb,max(h-.2,1.),h+.2,800))
    x=np.r_[0,np.diff(np.sign(np.diff(d[:,1]/d[:,0])))];ii=np.where((x!=0))[0];print('   u extrema',[(round(-np.log(d[i,2]),3),round(d[i,1]/d[i,0],4),'stable' if d[i,4]>0 else 'unst') for i in ii][:6])
