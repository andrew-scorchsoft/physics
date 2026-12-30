import mpmath as mp, sympy as sp
from model import *
mp.mp.dps=40
# identities
s=[sp.diff(sig,q) for q in X]; Ki=K.inv()
print('off-shell no-force identity V_nn-|ds|^2+4/3 s^2 =',sp.simplify(sp.diff(V,n1,2)-sum(s[i]*Ki[i,j]*s[j] for i in range(4) for j in range(4))+sp.Rational(4,3)*sig**2))
f=lambda e: sp.lambdify((*X,n1,n2),e,'mpmath')
dV=[f(sp.diff(V,q)) for q in X]
fV,fs=f(V),f(sig)
fVn=f(sp.diff(V,n1))
fH=f(sp.hessian(V,X)); fv=f(sp.Matrix([sp.diff(V,q,n1) for q in X])); fds=f(sp.Matrix(s)); fK=f(K); fnn=f(sp.diff(V,n1,2))
def crit(s1,s2,sgn):
    # unknown x and nu=n1/n2 with n2=sgn; add probe-extremality
    # guess: scan a3 , z
    import itertools
    for R2 in (1,2,4,8,16,30):
      for zz in (-40,-20,-10,-5,-2,2,5,10,20,40):
        for nu in ((0.7959,) if sgn>0 else (-0.89185,)):
          F=lambda A,B,C,Z,nu:[d(A,B,C,Z,nu*sgn,sgn) for d in dV]+[fVn(A,B,C,Z,nu*sgn,sgn)/(4*fs(A,B,C,Z,nu*sgn,sgn)*mp.sqrt(abs(fV(A,B,C,Z,nu*sgn,sgn))/6))-1]
          try:
            r=mp.findroot(F,(mp.log(mp.mpf(R2)/s1),mp.log(mp.mpf(R2)/s2),mp.log(R2),zz,nu),tol=1e-60,maxsteps=40)
          except Exception: continue
          A,B,C=r[0],r[1],r[2]
          if abs(mp.exp(C-A)-s1)<1e-3 and abs(mp.exp(C-B)-s2)<1e-3: return r
def analyse(r,sgn,verbose=True):
    x=list(r)[:4]; nn1,nn2=r[4]*sgn,mp.mpf(sgn); a=(*x,nn1,nn2)
    k=mp.sqrt(-fV(*a)/6); S=fs(*a); Kn=fK(*a); H=fH(*a); v=fv(*a); ds=fds(*a)
    # orthonormalise: K=L L^T, y=L^T x
    L=mp.cholesky(Kn); Li=L**-1
    M=Li*H*Li.T; E,Q=mp.eigsy(M)
    vv=Q.T*Li*v; ss=Q.T*Li*ds
    N2=-fnn(*a)/2-2*S**2/3; tot=0
    print('  s1,s2=',mp.nstr(mp.exp(x[2]-x[0]),8),mp.nstr(mp.exp(x[2]-x[1]),8),' n1,n2 (scaled)=',mp.nstr(nn1,12),sgn,' k=',mp.nstr(k,10),' R/N^(1/3)=',mp.nstr(mp.exp(x[2]/2),10),' L11/N^(1/3)=',mp.nstr(mp.exp(-(x[0]+x[1]+x[2])/3)/k,10))
    print('  rho_probe=',mp.nstr(fVn(*a)/(4*S*k),15), ' kappa^2 sigma L=',mp.nstr(S/k,10))
    for i in range(4):
        m2=E[i]/k**2; nu=mp.sqrt(4+m2); D=2+nu; t=vv[i]/(D*k)
        c=(ss[i]-t)**2/nu+t**2/2; tot2=(ss[i]-t)**2/nu+(t**2-ss[i]**2)/2
        N2+=c; tot+=tot2
        print('   mode',i,'m2L2=',mp.nstr(m2,10),'Delta=',mp.nstr(D,10),'s/sig=',mp.nstr(ss[i]/S,8),'t/sig=',mp.nstr(t/S,8),'contrib to C=',mp.nstr(tot2/(4*S*k),8))
    C=N2/(4*S*k)
    print('  C (eps_true=eps_probe+C/|n2|) =',mp.nstr(C,15),' via identity form',mp.nstr(tot/(4*S*k),15))
    return C,k,S
if __name__=='__main__':
    for nm,p,sg in (('p1',(2.87736,6.65331),1),('p2',(3.55091,6.34568),-1)):
        r=crit(*p,sg)
        if r is None: r=crit(*p,-sg)
        print(nm, None if r is None else [mp.nstr(q,20) for q in r])
        if r is not None: analyse(r,sg)
