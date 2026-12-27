import os
os.environ.setdefault('OMP_NUM_THREADS','2'); os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np, sympy as sp, pickle
import scipy.linalg as sl
z,De,q=sp.symbols('z Delta q')
_ns={'Symbol':sp.Symbol,'Integer':sp.Integer,'Rational':sp.Rational,'Pow':sp.Pow,'Mul':sp.Mul,'Add':sp.Add,'exp':sp.exp}
raw={k:sp.sympify(sp.S(eval(v,_ns))) for k,v in pickle.load(open(os.path.dirname(os.path.abspath(__file__))+'/eqs.pkl','rb')).items()}
v0=sp.symbols('a0 b0 e0 p0 y0'); v1=sp.symbols('a1 b1 e1 p1 y1'); v2=sp.symbols('a2 b2 e2 p2 y2'); V=v0+v1+v2
for k in raw: # strip assumptions
    raw[k]=raw[k].xreplace({s:sp.Symbol(s.name) for s in raw[k].free_symbols})
u=sp.Symbol('u') # u=1-z^2 to cancel analytic 0/0
Z2D=sp.Symbol('ZZ')
def clean(e,div):
    e=sp.powsimp(sp.expand_power_exp(e)); e=sp.cancel(sp.together(sp.expand(e.subs(z**(2*De),Z2D).subs(z**(2*De+2),Z2D*z**2).subs(z**(2*De+4),Z2D*z**4))))

    e=sp.expand(e)
    return sp.expand(e/div)
E3=[clean(raw['tt'],z),clean(raw['ss'],z),clean(raw['pp'],z)]
Emx=clean(raw['mx'],1); Ekg=clean(raw['kg'],z)
Ezz=clean(raw['zz'],z); Esz=raw['sz']
eqs=[E3[0],E3[1],E3[2],Emx,Ekg]
def lam(e):
    e=e.subs(Z2D,z**(2*De)); return sp.lambdify((z,De,q)+V,e,'numpy',cse=True)
# write powers so that z=0 is fine: z^(2D)/z etc
eqs=[sp.powsimp(sp.expand(e.subs(Z2D,z**(2*De)))) for e in eqs]
Fr=sp.lambdify((z,De,q)+V,eqs,'numpy',cse=True)
Jr=sp.lambdify((z,De,q)+V,[[sp.diff(e,w) for w in V] for e in eqs],'numpy',cse=True)
Fq=sp.lambdify((z,De,q)+V,[sp.diff(e,q) for e in eqs],'numpy',cse=True)
Fzz=sp.lambdify((z,De,q)+V,sp.powsimp(sp.expand(Ezz.subs(Z2D,z**(2*De)))),'numpy',cse=True)
Fsz=sp.lambdify((z,De,q)+V,Esz,'numpy')
sS=sp.Symbol('s'); FK=sp.lambdify((z,De,q)+V,raw['K'].subs(sS,0),'numpy',cse=True); FF2=sp.lambdify((z,De,q)+V,raw['F2'],'numpy')
def cheb(N):
    k=np.arange(N+1); x=np.cos(np.pi*k/N); c=np.r_[2,np.ones(N-1),2]*(-1)**k
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; Dm=np.outer(c,1/c)/(dX+np.eye(N+1)); Dm-=np.diag(Dm.sum(1))
    return (x+1)/2, 2*Dm   # z[0]=1 axis, z[N]=0 boundary
class P:
    def __init__(s,N,Delta,kap=0.):
        s.N=N; s.n=N+1; s.De=Delta; s.z,s.D=cheb(N); s.kap=kap; s.y=s.z.copy()
        if kap>0: s.z=np.sinh(kap*s.y)/np.sinh(kap); s.z[0]=1.; s.D=s.D/(kap*np.cosh(kap*s.y)/np.sinh(kap))[:,None]
        s.D2=s.D@s.D; s.I=np.eye(s.n)
    def der(s,X):
        U=X.reshape(5,s.n); return U,U@s.D.T,U@s.D2.T
    def args(s,X,q):
        U,U1,U2=s.der(X); return (s.z,float(s.De),q)+tuple(U)+tuple(U1)+tuple(U2)
    def res(s,X,q,a,jac=True):
        n=s.n;N=s.N; ar=s.args(X,q)
        with np.errstate(all='ignore'):
            F=np.array([np.broadcast_to(f,(n,)) for f in Fr(*ar)],float)
            FQ=np.array([np.broadcast_to(f,(n,)) for f in Fq(*ar)],float)
        U=ar[3:8]
        if jac:
            J0=Jr(*ar); J=np.zeros((5*n,5*n))
            for i in range(5):
                for j in range(5):
                    c=[np.broadcast_to(np.asarray(J0[i][j+5*m],float),(n,)) for m in range(3)]
                    J[i*n:(i+1)*n,j*n:(j+1)*n]=np.diag(c[0])+c[1][:,None]*s.D+c[2][:,None]*s.D2
        F=F.ravel().copy(); FQ=FQ.ravel().copy(); Fa=np.zeros(5*n)
        # boundary rows z=0 index N ; axis z=1 index 0
        rs=[N,n+N,2*n+N]
        s0=F[rs].sum(); 
        if jac: Js=J[rs].sum(0)
        F[N]=U[0][N]-U[1][N]; F[n+N]=U[2][N]-U[1][N]; F[2*n+N]=s0; FQ[rs]=0
        F[2*n]=U[2][0]; FQ[2*n]=0
        F[3*n+N]=U[3][N]-a; FQ[3*n+N]=0; Fa[3*n+N]=-1
        if jac:
            J[rs]=0; J[N,N]=1;J[N,n+N]=-1;J[n+N,2*n+N]=1;J[n+N,n+N]=-1;J[2*n+N]=Js
            J[2*n]=0;J[2*n,2*n]=1; J[3*n+N]=0;J[3*n+N,3*n+N]=1
            return F,J,Fa,FQ
        return F
    # solve with extra scalar unknown a (or q) and extra linear condition c.X + ca*a = val
    def newton(s,X,q,a,free='a',cond=None,tol=1e-9,itmax=25,verb=False,damp=True):
        n=5*s.n
        for it in range(itmax):
            F,J,Fa,FQ=s.res(X,q,a)
            if cond is None: dX=sl.solve(J,-F); dl=0
            else:
                c,cl,val=cond; lamv=a if free=='a' else q
                M=np.zeros((n+1,n+1)); M[:n,:n]=J; M[:n,n]=Fa if free=='a' else FQ; M[n,:n]=c; M[n,n]=cl
                r=np.r_[F,c@X+cl*lamv-val]; d=sl.solve(M,-r); dX=d[:n]; dl=d[n]
            sc=np.repeat([np.maximum(1,np.abs(b).max()) for b in X.reshape(5,s.n)],s.n); st=np.abs(dX/sc).max(); f=min(1,1.0/st) if damp else 1
            X=X+f*dX
            if free=='a': a+=f*dl
            else: q+=f*dl
            if verb: print(it,st,np.abs(F).max())
            if not np.isfinite(st): return None
            if st<tol: return X,q,a
        return (X,q,a) if st<1e-7 else None
    def diag(s,X,q):
        ar=s.args(X,q); m=slice(1,s.N) # avoid ends
        with np.errstate(all='ignore'):
            zz=np.abs(Fzz(*ar)); sz=np.abs(Fsz(*ar)); K=FK(*ar)*np.ones(s.n); F2=FF2(*ar)*np.ones(s.n)
        g=(s.z<0.97); K1=K[g]
        U=ar[3:8]
        # K on whole range by polynomial fit through interior points
        return dict(zz=np.nanmax(zz[1:]),sz=np.nanmax(sz),Kmax=K1.max(),Kax=np.polynomial.chebyshev.Chebyshev.fit(s.z[(s.z>.6)&(s.z<.97)],K[(s.z>.6)&(s.z<.97)],8)(1.),F2=F2.min(),phi0=U[4][0],psi=U[4][s.N],ab=U[0][0]-U[1][0],b0=U[1][s.N],vevr=np.exp(s.De*U[1][s.N]/2)*U[4][s.N],B0=np.exp(U[1][0]))
    def interp(s,X,s2):
        out=[]
        for f in X.reshape(5,s.n):
            cc=np.polynomial.chebyshev.chebfit(2*s.y-1,f,s.N); yy=s2.z if s.kap==0 else np.arcsinh(s2.z*np.sinh(s.kap))/s.kap; out.append(np.polynomial.chebyshev.chebval(2*yy-1,cc))
        return np.concatenate(out)
