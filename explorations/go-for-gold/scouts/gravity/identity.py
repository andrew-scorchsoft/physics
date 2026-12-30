"""Check, in 60-digit arithmetic, the identity behind 'M positive definite => no closed timelike curves' (abelian case of 1709.03985):
  S(x) := B C - A D  (2x2 minor of the harmonic functions at fixed x2)  =  Q2(y) + l2 |sum q_a y_a|^2 + l0 l1
with y_a=(x-P2_a) z_a, |z_a|^2=1/r_a, |z_a-z_b|^2=r_ab/(r_a r_b); Q2 = bubble-equation form; and I4 = S0 S2 - S1^2 for S=S0 x^2+2 S1 x+S2."""
from mpmath import mp, mpf, matrix, lu_solve, sqrt, eigsy
import random
mp.dps=60
def run(n,seed):
    R=random.Random(seed); g=lambda s=1: mpf(R.gauss(0,s))
    while True:
        q=[mpf(R.choice([-3,-2,-1,1,2,3])) for _ in range(n-1)]; q.append(1-sum(q))
        if q[-1]!=0: break
    l=[mpf(R.uniform(.3,3)) for _ in range(3)]
    X=[[g(.3) for _ in range(3)] for _ in range(n)]; P0=[g() for _ in q]; P1=[a+g(.3) for a in P0]
    d=lambda u,v: sqrt(sum((a-b)**2 for a,b in zip(u,v)))
    r=[[d(a,b) for b in X] for a in X]; N=range(n)
    al=[[q[a]*q[b]/r[a][b]*((P0[b]-P0[a])*(P1[b]-P1[a])-l[2]*r[a][b]) if a!=b else mpf(0) for b in N] for a in N]
    M=matrix(n-1,n-1); B=matrix(n-1,1)
    for a in range(1,n):
        B[a-1]=sum(q[a]*q[b]*(l[0]*(P0[b]-P0[a])+l[1]*(P1[b]-P1[a])) for b in N)
        for b in range(1,n): M[a-1,b-1]=al[a][b]-(sum(al[a]) if a==b else 0)
    P2=[mpf(0)]+list(lu_solve(M,B)); P=[P0,P1,P2]
    pd=min(eigsy(M,eigvals_only=True))>0
    p=[g(.5) for _ in range(3)]; ra=[d(p,x) for x in X]; H=lambda c: sum(c[a]/ra[a] for a in N)
    k=[[q[a]*P[I][a] for a in N] for I in range(3)]
    V=H(q);K=[H(k[I]) for I in range(3)]
    L=[l[I]-H([k[(I+1)%3][a]*k[(I+2)%3][a]/q[a] for a in N]) for I in range(3)]
    m0=-sum(l[I]*sum(k[I]) for I in range(3))/2; Mm=m0+H([k[0][a]*k[1][a]*k[2][a]/q[a]**2 for a in N])/2
    Z=[L[I]+K[(I+1)%3]*K[(I+2)%3]/V for I in range(3)]; mu=Mm+sum(K[I]*L[I] for I in range(3))/2/V+K[0]*K[1]*K[2]/V**2
    I4=Z[0]*Z[1]*Z[2]*V-mu**2*V**2
    c=sum(q[a]*sum(l[I]*P[I][a] for I in range(3)) for a in N)
    def S(x):
        f=[q[a]*(x-P2[a]) for a in N]
        A=H(f);Bb=-H([f[a]*P1[a] for a in N])-l[0];C=-H([f[a]*P0[a] for a in N])-l[1];D=H([f[a]*P0[a]*P1[a] for a in N])-(l[2]*x-c)
        return Bb*C-A*D
    def rhs(x):
        t=[x-P2[a] for a in N]; zz=lambda a,b:(1/ra[a]+1/ra[b]-r[a][b]/(ra[a]*ra[b]))/2
        Q=sum(-al[a][b]*(t[a]**2*zz(a,a)+t[b]**2*zz(b,b)-2*t[a]*t[b]*zz(a,b)) for a in N for b in range(a))
        return Q+l[2]*sum(q[a]*q[b]*t[a]*t[b]*zz(a,b) for a in N for b in N)+l[0]*l[1]
    x=g(2); e1=abs(S(x)-rhs(x))/abs(S(x))
    s2=S(mpf(0)); s0=(S(mpf(1))+S(mpf(-1)))/2-s2; s1=(S(mpf(1))-S(mpf(-1)))/4
    return pd,e1,abs(s0-Z[2]*V)/abs(s0),abs(s0*s2-s1**2-I4)/abs(I4),I4,Z[2]*V,I4-l[0]*l[1]*Z[2]*V
res=[run(n,s) for n in (2,3,4,5) for s in range(400)]
print("max rel error: identity %s, S0=Z2V %s, I4=det %s"%tuple(mp.nstr(max(r[i] for r in res),3) for i in (1,2,3)))
P=[r for r in res if r[0]]
print("cases",len(res)," M pos-def",len(P)," with I4<=0:",sum(r[4]<=0 for r in P)," with I4<l0 l1 Z2V:",sum(r[6]<0 for r in P)," min I4",mp.nstr(min(r[4] for r in P),4))
