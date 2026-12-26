import sys,numpy as np
from dp import dp
def setup(argv):
    if argv[0]=='GR':
        a=float(argv[1]); s3=np.sqrt(3); bh=(1+a)**-.75; Q2=3*a*(1+a)**3
        X=lambda p,b:-6*np.cosh(p/s3)+Q2*b**4*np.exp(-p/s3)/2
        return X,(lambda al:al**3/(6*s3)),bh,3*(1+a)**3,np.sqrt(3)*a/2,1/(6*s3)
    from t4 import Th
    T=Th(float(argv[2]),float(argv[1]))
    return (lambda p,b:T.U(p)+T.C0*b**4*T.K(p)/2),T.W,T.z,T.C0,2*T.s,-1/(24*T.s)
i=sys.argv.index('--'); X,W,bh,C0,al0,wc=setup(sys.argv[1:i]); lo,hi,b0,h,dt=map(float,sys.argv[i+1:])
ph,out=dp(X,W,bh,lo,hi,b0*bh,dt=dt,h=h,save=int(1/dt))
print(sys.argv[1:],'C0 %.5f alpha_sol %.4f W coeff %.4f'%(C0,al0,wc))
for b,E in out:
    A=np.array([-20,-10,-6,-4,-3,-2,-1,-.5,0,.5,.8,.9,1,1.1,1.2,1.5,2,3,4,6,10,20,40])*al0
    ok=(abs(A*b)<0.6)&(A*b>lo); Ei=np.interp(A*b,ph,E); e0=np.interp(al0*b,ph,E)
    print(' b/bh %.4f E(sol)%.4f'%(b/bh,e0),' E-Esol:',' '.join('%g:%.4g'%(x/al0,y-e0) for x,y in zip(A[ok],Ei[ok])))
b,E=out[-1]
print(' conformal: E b^3/|phi|^3 at phi=',' '.join('%.2f:%.4f'%(p,np.interp(p,ph,E)*b**3/abs(p)**3) for p in(-.6,-.4,-.3,-.2,-.1,.1,.2,.3,.4,.6)))
