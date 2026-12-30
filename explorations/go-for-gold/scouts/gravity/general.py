"""General asymptotics (4D flat, 5D flat, AdS...).  H(p;x0,x1,x2)=h(x)+sum_a q_a prod_I(x_I-P_Ia)/r_a, h = any multilinear cubic (8 constants).
Bubble eqs: sum_b q_a q_b Pi0 Pi1 Pi2/r_ab = q_a h(P_a)  <=>  Mhat P2 = q h(P0,P1,0),
Mhat_ab = q_a q_b Pi0 Pi1/r_ab (a!=b), Mhat_aa = -sum_b(...) - q_a d_2h(P0a,P1a).
Identity: S(x2)=BC-AD = Mhat[y,y] + S_h(x2).  I4 = S0 S2 - S1^2.  So Mhat>0 and I4(h)>=0 (right branch) => I4>0 everywhere."""
from mpmath import mp,mpf,matrix,lu_solve,sqrt,eigsy
import random; mp.dps=50
def run(n,seed):
    R=random.Random(seed); g=lambda s=1: mpf(R.gauss(0,s))
    q=[mpf(R.choice([-3,-2,-1,1,2,3])) for _ in range(n)]; N=range(n)
    X=[[g(.5) for _ in range(3)] for _ in N]; P0=[g() for _ in N]; P1=[a+g(.3) for a in P0]
    # random h with I4(h)>0 and S_h positive definite, by rejection:  h=A x0x1+B x0+C x1+D, each linear in x2
    while True:
        h=[[g(),g()] for _ in range(4)]   # [const, coefficient of x2] for A,B,C,D
        def Sh(x): A,B,C,D=[c[0]+c[1]*x for c in h]; return B*C-A*D
        s2=Sh(mpf(0)); s0=(Sh(mpf(1))+Sh(mpf(-1)))/2-s2; s1=(Sh(mpf(1))-Sh(mpf(-1)))/4
        if s0>0 and s0*s2-s1**2>0: break
    d=lambda u,v: sqrt(sum((a-b)**2 for a,b in zip(u,v)))
    r=[[d(a,b) for b in X] for a in X]
    al=[[q[a]*q[b]/r[a][b]*(P0[b]-P0[a])*(P1[b]-P1[a]) if a!=b else mpf(0) for b in N] for a in N]
    hh=lambda a,k: h[0][k]*P0[a]*P1[a]+h[1][k]*P0[a]+h[2][k]*P1[a]+h[3][k]
    M=matrix(n,n);B=matrix(n,1)
    for a in N:
        B[a]=q[a]*hh(a,0)
        for b in N: M[a,b]=al[a][b]
        M[a,a]=-sum(al[a])-q[a]*hh(a,1)
    P2=list(lu_solve(M,B)); pd=min(eigsy(M,eigvals_only=True))>0
    out=[]
    for _ in range(12):
        c=R.choice(X); w=10**R.uniform(-3,1); p=[u+g(w) for u in c]; ra=[d(p,x) for x in X]
        def S(x):
            f=[q[a]*(x-P2[a])/ra[a] for a in N]
            A,Bb,C,D=[c[0]+c[1]*x for c in h]
            A+=sum(f);Bb-=sum(f[a]*P1[a] for a in N);C-=sum(f[a]*P0[a] for a in N);D+=sum(f[a]*P0[a]*P1[a] for a in N); return Bb*C-A*D
        x=g(2); t=[x-v for v in P2]
        Y=sum(M[a,b]*t[a]*t[b]*(1/ra[a]+1/ra[b]-r[a][b]/(ra[a]*ra[b]))/2 for a in N for b in N)+Sh(x)
        s2=S(mpf(0)); s0=(S(mpf(1))+S(mpf(-1)))/2-s2; s1=(S(mpf(1))-S(mpf(-1)))/4
        out.append((abs(S(x)-Y)/abs(Y),s0>0 and s0*s2-s1**2>0))
    # bubble constraint <h,total charge>=0
    return pd,max(o[0] for o in out),all(o[1] for o in out),abs(sum(q[a]*(hh(a,0)+P2[a]*hh(a,1)) for a in N))
from collections import Counter
res=[run(n,s) for n in (2,3,4,6) for s in range(1500)]
print("identity max rel err",mp.nstr(max(r[1] for r in res),3)," sum rule",mp.nstr(max(r[3] for r in res),3))
print("(Mhat pos-def, I4>0 at 12 sampled points):",Counter((bool(r[0]),bool(r[2])) for r in res))
