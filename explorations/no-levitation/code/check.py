from sympy import *
# general static axisymmetric check: compute Ricci directly from 4-metric for Weyl-class and others
def ricci(g,X):
    n=len(X); gi=g.inv().applyfunc(simplify)
    G=[[[sum(gi[a,d]*(diff(g[d,b],X[c])+diff(g[d,c],X[b])-diff(g[b,c],X[d])) for d in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    R=zeros(n)
    for b in range(n):
        for c in range(b,n):
            R[b,c]=R[c,b]=sum(diff(G[a][b][c],X[a])-diff(G[a][b][a],X[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(n)) for a in range(n))
    return R
def residual(g,X,phi,Lam,num):
    n=len(X); R=ricci(g,X); gi=g.inv()
    F=zeros(n)
    for i in range(1,n):
        F[i,0]=diff(phi,X[i]); F[0,i]=-F[i,0]
    FF=F*gi*F.T
    F2=sum(gi[a,c]*gi[b,d]*F[a,b]*F[c,d] for a in range(n) for b in range(n) for c in range(n) for d in range(n) if gi[a,c]!=0 and gi[b,d]!=0)
    E=R-2*(FF-g*F2/4)-Lam*g
    return max(abs(N_(e.subs(num))) for e in E)
N_=lambda e: Float(re(e.evalf(30)))
def lap(f,g,X):
    h=g[1:,1:]; hi=h.inv(); s=sqrt(h.det()); Y=X[1:]
    return sum(diff(s*sum(hi[i,j]*diff(f,Y[j]) for j in range(3)),Y[i]) for i in range(3))/s
def grad2(a,b,g,X):
    hi=g[1:,1:].inv(); Y=X[1:]
    return sum(hi[i,j]*diff(a,Y[i])*diff(b,Y[j]) for i in range(3) for j in range(3))
def test(name,g,X,phi,Lam,num):
    print(name,'EM residual',residual(g,X,phi,Lam,num).n(3))
    N=sqrt(-g[0,0]); 
    for m,q in [(1,1),(1,Rational(7,3)),(1,-3),(2,-2),(3,Rational(1,2))]:
        U=m*N-q*phi; mm=Rational(m*m)/q**2
        lhs=lap(U,g,X)
        rhs=((1-2*mm)*grad2(N,U,g,X)+Rational(m)/q**2*grad2(U,U,g,X))/N-m*Lam*N-m/N*(1-mm)*grad2(N,N,g,X)
        print('  m,q',m,q,'lhs-rhs',N_((lhs-rhs).subs(num)).n(3),'lhs',N_(lhs.subs(num)).n(6))
t,r,th,p,x,y,rho,z=symbols('t r theta p x y rho z',positive=True)
R_=Rational
# 1. charged C-metric with Lambda (non-spherical, static, dS)
m0,e,A,L=R_(1,10),R_(1,17),R_(1,2),R_(1,5)
F=lambda s: 1-s**2-2*m0*A*s**3-e**2*A**2*s**4      # G(x)
Gx=F(x); Fy=-(F(y)) - L/(3*A**2)
# ds2 = 1/(A^2(x+y)^2)[-F(y)dt2 + dy2/F(y)+dx2/G+G dp2], choose sign conv numerically
for sgn in (1,-1):
    GX=1-x**2-2*m0*A*x**3-e**2*A**2*x**4
    FY=-(1-y**2+2*m0*A*y**3-e**2*A**2*y**4)-L/(3*A**2)
    g=diag(-FY,1/FY,1/GX,GX)/(A**2*(x+y)**2)
    num={y:R_(17,10),x:R_(3,10)} 
    test('C-metric sgn%d'%sgn,g,[t,y,x,p],sgn*e*y,L,num)
    break
# 2. electrified Weyl: Harrison-type transform of Curzon solution (non spherical) Lam=0, q/m arbitrary
M=R_(1,2); RR=sqrt(rho**2+z**2); psi=-M/RR; k=-M**2*rho**2/(2*RR**4)
# two-Curzon superposed? use psi harmonic oblate: psi=-M/R - a*(2z^2-rho^2)/R^5/2 would need k; keep Curzon
c=R_(1,3); V0=exp(psi); Nn=(1-c**2)*V0/(1-c**2*V0**2); ph=c*(1-V0**2)/(1-c**2*V0**2)
g=diag(-Nn**2,exp(2*k)/Nn**2,exp(2*k)/Nn**2,rho**2/Nn**2)
test('charged Curzon',g,[t,rho,z,p],ph,0,{rho:R_(13,10),z:R_(7,10)})
# 3. RNdS
f=1-R_(2)*R_(3,10)/r+R_(1,4)/r**2-R_(1,10)*r**2/3
g=diag(-f,1/f,r**2,r**2*sin(th)**2)
test('RNdS (Q>M)',g,[t,r,th,p],-R_(1,2)/r,R_(1,10),{r:R_(11,10),th:R_(9,10)})
