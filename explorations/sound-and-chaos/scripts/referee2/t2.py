# random counterexample searches: (a) one scalar, every local boundary slope B'; (b) two scalars, curved target
from core import *
import time,sys
rng=np.random.default_rng(int(sys.argv[1])); t0=time.time()
def onesc(n,s):
    d=n+1;m2=-s*(d-s)
    g=rng.uniform(0,1.6); B0=(m2+n*d*g*g)/2; c3,c4,c6=rng.normal(0,.15),rng.normal(0,.2),rng.normal(0,.03)
    if abs(d-3*s)<1e-9 or s*2>=d-s-1e-9: c3=0
    U=lambda f:-n*d*np.cosh(g*f)+B0*f*f+c3*f**3+c4*f**4+c6*f**6
    U1=lambda f:-n*d*g*np.sinh(g*f)+2*B0*f+3*c3*f*f+4*c4*f**3+6*c6*f**5
    U2=lambda f:-n*d*g*g*np.cosh(g*f)+2*B0+6*c3*f+12*c4*f*f+30*c6*f**4
    return U,U1,U2,(g,c3,c4,c6)
cnt=dict(tot=0,dst=0,rob=0,viol_st=0,viol_unst=0); mx=-9; mg=9; viol=[]
while time.time()-t0<25:
    n,s=[(2,1.),(3,1.4),(2,.7),(3,1.)][rng.integers(4)]; d=n+1
    U,U1,U2,par=onesc(n,s); ph=rng.uniform(.2,3)*rng.choice([-1,1]); L=7.
    try:
        xs=np.linspace(-1e-4,-L,500); h=1e-4; Y=[]
        for e in(-h,0,h):
            S=sol(U,U1,U2,n,ph+e,L,rtol=1e-11,xs=xs); o=obs(U,n,ph+e,S); a,b=coef(n,s,xs[-1],S.y[0,-1],S.y[1,-1]); Y.append((a,b,np.log(o['T']),o['delta'],S.y[0]))
    except Exception: continue
    a,b=Y[1][:2]; da,db,dT=[(Y[2][i]-Y[0][i])/(2*h) for i in range(3)]; bd=Y[1][3]/(2*n)-(n-1)/(2*n)
    chi=Y[2][4]-Y[0][4]; dst=(not np.any(chi[1:]*chi[:-1]<0)) and da>0; cnt['tot']+=1; cnt['dst']+=dst
    # Dirichlet
    cd=(1-dT*s*a/da)/n
    def rec(c,st,tag):
        global mx,mg
        if st:
            mx=max(mx,c*n); mg=min(mg,bd-c)
            if c>bd+1e-5: cnt['viol_st']+=1; viol.append((n,s,par,ph,tag,c,bd))
        elif c>bd+1e-5: cnt['viol_unst']+=1
    rec(cd,dst,'D')
    if s in(1.,1.4) and (n,s)!=(3,1.):   # b extraction clean enough
        for t in np.tan(np.linspace(-1.5,1.5,41)):
            Bp=db/da+t; dph=((d-s)*b-s*a*Bp)/(db-Bp*da); rec((1-dT*dph)/n, dst and t>0,('R',t)); cnt['rob']+=1
print('single',cnt,'max n cs2 stable',mx,'min gap',mg,viol[:4],flush=True)
# (b)
def two(n,s1,s2):
    d=n+1; m=[-s1*(d-s1)/2,-s2*(d-s2)/2]; c=rng.normal(0,.12,3); k=rng.uniform(-.1,.5)
    U=lambda x,y:-n*d+m[0]*x*x+m[1]*y*y+c[0]*x**4+c[1]*y**4+4*c[2]*x*x*y*y
    dU=lambda x,y:(2*m[0]*x+4*c[0]*x**3+8*c[2]*x*y*y, 2*m[1]*y+4*c[1]*y**3+8*c[2]*x*x*y)
    return U,dU,k,c
def sol2(U,dU,k,n,ph,L,xs):
    d=n+1; u=U(*ph); g=dU(*ph); G=1+k*ph[0]**2
    if u>=0 or G<=.1: raise ValueError
    h=1e-6; p=[n*g[0]/u,n*g[1]/(G*u)]; N=p[0]**2+G*p[1]**2
    y0=[ph[0]-h*p[0],ph[1]-h*p[1],p[0],p[1],-h*N/(2*n),-h*u/n+h*h/2*d*u/n]
    def rhs(x,y):
        a,b,p1,p2,l,F=y;q=np.exp(l);u=U(a,b);g=dU(a,b);G=1+k*a*a;Gp=2*k*a;D=q*F
        return [p1,p2,(g[0]-p1*u/n)/D+Gp/2*p2*p2,(g[1]/G-p2*u/n)/D-Gp/G*p1*p2,(p1*p1+G*p2*p2)/(2*n),d*F+u/(n*q)]
    S=solve_ivp(rhs,(-h,-L),y0,method='DOP853',rtol=1e-11,atol=1e-13,t_eval=xs)
    if S.status!=0: raise ValueError
    y=S.y[:,-1]; Ch=-u/n; f0=y[5]/np.exp(y[4]); return S.y, np.log(Ch/np.sqrt(f0)), Ch/f0
c2=dict(tot=0,st=0,viol_st=0,viol_unst=0); mx=-9;mg=9;viol=[]
while time.time()-t0<55:
    n=int(rng.integers(2,4)); s1,s2=1.,.8; d=n+1; U,dU,k,c=two(n,s1,s2); ph=rng.uniform(.2,2.5,2); L=7.; xs=np.linspace(-1e-3,-L,400); h=1e-4
    al=lambda Y:np.array([coef(n,s1,xs[-1],Y[0,-1],Y[2,-1])[0],coef(n,s2,xs[-1],Y[1,-1],Y[3,-1])[0]])
    try:
        Y0,T0,dl=sol2(U,dU,k,n,ph,L,xs); J=[];gT=[];X=[]
        for i in(0,1):
            e=np.eye(2)[i]*h; A,TA,_=sol2(U,dU,k,n,ph+e,L,xs); B,TB,_=sol2(U,dU,k,n,ph-e,L,xs)
            J.append((al(A)-al(B))/(2*h)); gT.append((TA-TB)/(2*h)); X.append((A[:2]-B[:2])/(2*h))
    except Exception: continue
    J=np.array(J).T; det=X[0][0]*X[1][1]-X[0][1]*X[1][0]; st=np.all(det>0) and np.linalg.det(J)>0
    dph=np.linalg.solve(J,np.array([s1,s2])*al(Y0)); cs=(1-np.dot(gT,dph))/n; bd=dl/(2*n)-(n-1)/(2*n)
    c2['tot']+=1;c2['st']+=int(st)
    if st:
        mx=max(mx,cs*n);mg=min(mg,bd-cs)
        if cs>bd+1e-5: c2['viol_st']+=1; viol.append((n,k,c,ph,cs,bd))
    elif cs>bd+1e-5: c2['viol_unst']+=1
print('two',c2,'max n cs2 stable',mx,'min gap',mg,viol[:4])
