# random double-precision trajectories must lie inside the enclosures: narrow (Taylor model at the parameter point) and wide (cell range); eta above its lower bound
import numpy as np, subprocess, sys
from num2 import star
from scipy.integrate import solve_ivp
from num2 import rhs, alg
rg=np.random.default_rng(int(sys.argv[1])); bad=0;cnt=0;cq=0;bq=0;wmax=0;sl=1e9;cells=0
leaf=[l.split() for f in sys.argv[2:] for l in open(f) if l.startswith('OK')]
for t in rg.permutation(len(leaf))[:250]:
    _,ls,i,lf,j=leaf[t][:5]; ls,i,lf,j=int(ls),int(i),int(lf),int(j); ps,pf=rg.uniform(-1,1,2)
    if rg.random()<.3: ps=float(np.sign(ps))
    if rg.random()<.3: pf=float(np.sign(pf))
    out=subprocess.run(['./prove','dump',*map(str,(ls,i,lf,j)),repr(float(ps)),repr(float(pf))],capture_output=True,text=True).stdout.split('\n')
    s=(i+.5+.5*ps)/2**ls; f=(j+.5+.5*pf)/2**lf; rows=np.array([[float(x) for x in l.split()[1:]] for l in out if l.startswith('D ')])
    assert ' ok=1' in ' '.join(out); cells+=1
    x=rows[:,0]+.5*np.log(.25); th=s*f; 
    S=solve_ivp(lambda x,u:rhs(x,u,s,f),(-15,x[-1]),[1/3,1,3,(4/3+2*th)/5,9.+27*th],method='DOP853',rtol=1e-12,atol=1e-14,t_eval=x)
    for r,u in zip(rows,S.y.T):
        for c in range(4):
            lo,hi,Lo,Hi=r[2+4*c:6+4*c]; tol=2e-11*max(1,abs(u[c])); cnt+=1; wmax=max(wmax,hi-lo)
            if not(lo-tol<=u[c]<=hi+tol and Lo-tol<=u[c]<=Hi+tol): bad+=1; print('OUT',s,f,r[0],c,u[c],lo,hi)
        if u[4]<r[18]-1e-6: bad+=1; print('ETA',s,f,r[0],u[4],r[18])
        sl=min(sl,r[18]/u[4])
    # ranges of P,F,lambda,sigma,z-v,T (and T must be reported whenever P>=0): values recomputed from K=m/n^2 etc. in original variables
    Q=[(l.split()[0],[float(y) for y in l.split()[1:]]) for l in out if l.startswith('Q')]; cen=True
    qs=[]; 
    for k,(nm,r) in enumerate(Q):
        if nm!='Q': continue
        if len(qs)==11: cen=False
        a,b=r[:2]; tt=rg.uniform(a,b); xx=.5*np.log(tt) if cen and tt>0 else (tt+.5*np.log(.25) if not cen else -15.); TT=Q[k-1][1][2:] if Q[k-1][0]=='QT' else None; qs.append((max(xx,-15.),r,TT))
    D=solve_ivp(lambda x,u:rhs(x,u,s,f),(-15.01,x[-1]+1e-9),[1/3,1,3,(4/3+2*th)/5,9.+27*th],method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True).sol
    for xx,r,TT in qs:
        V,Y,Xi,C,et=D(xx); r2=np.exp(2*xx); H=1e-9 # derivative-free: lambda,sigma from the affine rhs in eta
        from decimal import Decimal
        th_,Z,E,q,w1,G,g,wE,nu,n,a,U,DD,N1,NK,A,F,Ra,om=alg(r2,[V,Y,Xi,C],s,f)
        r0=rhs(xx,[V,Y,Xi,C,0.],s,f)[4]; lam=rhs(xx,[V,Y,Xi,C,1.],s,f)[4]-r0
        v=th*r2*V; y=th*th*r2*Y; aa=(1+y-v)/np.sqrt(1-2*v); nn=(v+y)/np.sqrt(1-2*v); K=NK/DD; b=aa*aa-1; sc=th*th*r2
        val=[2*Y-r2*nu**2,F,lam,r0,U]
        for z,(lo,hi) in zip(val,zip(r[2::2],r[3::2])):
            cq+=1
            if not(lo-1e-7*(1+abs(z))<=z<=hi+1e-7*(1+abs(z))): bq+=1; print('RANGE',s,f,xx,z,lo,hi)
        if TT is None:
            if val[0]>1e-9: bq+=1; print('T not checked',s,f,xx)
        elif sc>1e-6:
            T=DD**2*(2*b+2*nn**2*(1-b)*K-K*K*(aa*aa*b-4*aa*aa*nn**2+2*nn**4))/sc; cq+=1
            if not(TT[0]-1e-6*(1+abs(T))<=T<=TT[1]+1e-6*(1+abs(T))): bq+=1; print('T',s,f,xx,T,TT)
print('condition ranges compared',cq,'outside',bq)
print('cells',cells,'comparisons',cnt,'outside',bad,'widest point enclosure %.2e'%wmax,'lowest ratio (eta bound)/eta %.3f'%sl)
