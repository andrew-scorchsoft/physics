# 30-digit Taylor integration of the linear star at s=1/3, regular centre expansion by tiny start
from mpmath import mp,mpf,log
mp.dps=32
K=mpf(3); N=24
def step(u,h):
    V=[[a] for a in u]; E=[1/(1-2*u[0])]; w=[];g=[];A=[];B=[];wg=[];wE=[];gX=[]
    cv=lambda a,b,n:sum(a[i]*b[n-i] for i in range(n+1))
    for m in range(N):
        if m: E.append(2*E[0]*sum(V[0][j]*E[m-j] for j in range(1,m+1)))
        A.append(V[0][m]+V[1][m]); B.append(4*V[0][m]+2*V[1][m]); w.append(V[1][m]+V[2][m]); g.append(cv(A,E,m)); wg.append(cv(w,g,m)); wE.append(cv(w,E,m)); gX.append(g[m]-V[3][m])
        F=[(3 if m==0 else 0)-g[i]-wE[i]+K*gX[i] if False else None for i in range(0)]
        Fx=[(3 if i==0 else 0)-g[i]-wE[i]+K*gX[i] for i in range(m+1)]
        d=[V[2][m]-V[0][m],2*V[1][m]-wg[m],2*V[2][m]-K*wg[m],cv(V[3],Fx,m)-cv(g,g,m)-cv(B,E,m)]
        for i in range(4): V[i].append(d[i]/(m+1))
    return V
def ev(V,h): return [sum(c*h**j for j,c in enumerate(v)) for v in V]
def star(uc,z0=mpf(10)**-16):
    # second-order start: error O(z0^2) relative
    q=uc; z=z0; g1=(mpf(1)/3+q); w1=1+q
    # eps(r)=1-a r^2.. : y=q z_c - w g/2, z=z_c-K w g/2 with z_c central scaling
    y=q*z-w1*g1*z*z/2; zz=z-K*w1*g1*z*z/2; v=z/3-K*w1*g1*z*z/10
    # X = 3/K - a z : solve linear order from X' : X=1-a z, X'=-2 a z
    # -2a = -(4/3+2q)+ (3/K)(-g1-w1)+ K(3/K)(g1) + a*(... ) : X(3+K g-K X): d/dz -> (3/K)(K g1+K a - g1 - w1) + 0
    X0=3/K; a=((mpf(4)/3+2*q)-X0*(K*g1-g1-w1))/(2+K*X0); X=X0-a*z
    u=[v,y,zz,X]; h=mpf(1)/16
    while True:
        V=step(u,h); n=ev(V,h)
        if n[1]<=0:
            x=h/2
            for _ in range(60):
                f=sum(c*x**j for j,c in enumerate(V[1])); df=sum(j*c*x**(j-1) for j,c in enumerate(V[1]) if j); dx=f/df; x-=dx
                if abs(dx)<mpf(10)**-29: break
            if 0<=x<=h: return ev(V,x)
            h/=2; continue
        if n[0]>.2: h=mpf(1)/64
        u=n
a,b=mpf('.2640713'),mpf('.2640714'); fa,fb=star(a)[3],star(b)[3]
for _ in range(7):
    c=b-fb*(b-a)/(fb-fa); a,fa,b=b,fb,c; r=star(b); fb=r[3]
    if abs(b-a)<mpf(10)**-22: break
print('q*',mp.nstr(b,18),'C*',mp.nstr(r[0],18),'X_T',mp.nstr(fb,3))
