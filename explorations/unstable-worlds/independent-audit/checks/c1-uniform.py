# uniform three-scalar potential of 2610.08939 sec 3.5 at u-parametrised points: masses, to test "64.70<u<161.50", p1,p2
import mpmath as mp
mp.mp.dps=40
def pt(u):
    u=mp.mpf(u); e2=(u*u-8*u+720)/(4*(u*u+512)); e3=(u-26)*(u*u-88*u+2800)/(54*(u-48)*(u*u+512))
    return [mp.re(z) for z in mp.polyroots([1,-1,e2,-e3],maxsteps=500,extraprec=200)]
def fl(A):
    a1,a2,a3=A
    F=lambda a,b,c: mp.mpf(2)/3*a/(b*c)*(b*b-5*a*a+c*c-6*b*c+12*a*(b+c))
    f1=mp.sqrt(abs(F(a1,a2,a3)));f2=mp.sqrt(abs(F(a2,a1,a3)));f3=mp.sqrt(abs(F(a3,a1,a2)))
    best=min(((s2,s3) for s2 in(1,-1) for s3 in (1,-1)),key=lambda s:abs(f1+s[0]*f2+s[1]*f3))
    return [f1,best[0]*f2,best[1]*f3]
def R6(A):
    a,b,c=A; r=lambda a,b,c:(a*a-b*b-c*c+6*b*c)/(a*b*c)
    return 2*(r(a,b,c)+r(b,a,c)+r(c,a,b))
def masses(u,three=False):
    A=pt(u); f=fl(A)
    # G=*6 w ; G components g_a j_b j_c coefficient: f_a A_b A_c/A_a ; closed iff any. add 3-form C=x*psi-type: dpsit=4 sum jj -> shifts all three equally
    V0=A[0]*A[1]*A[2]; g=[f[i]*V0/A[i]**2 for i in range(3)]
    # Einstein frame 5d: A_a=A_a0 exp(x_a); V6=prod A_a
    def V(x,xi):
        B=[A[i]*mp.e**x[i] for i in range(3)]; v=B[0]*B[1]*B[2]
        G2=sum(((g[i]+xi)*B[i]/ v)**2 for i in range(3))
        return (-R6(B)+G2/2)*(v/V0)**(-mp.mpf(2)/3)
    x0=[mp.mpf(0)]*4
    h=mp.mpf(10)**-10
    def W(y): return V(y[:3],y[3])
    n=4
    def d2(i,j):
        def s(a,b):
            y=x0[:]; y[i]+=a*h; y[j]+=b*h; return W(y)
        return (s(1,1)-s(1,-1)-s(-1,1)+s(-1,-1))/(4*h*h)
    H=mp.matrix(n,n)
    for i in range(n):
        for j in range(n): H[i,j]=d2(i,j)
    grad=[(W([x0[k]+(h if k==i else 0) for k in range(4)])-W([x0[k]-(h if k==i else 0) for k in range(4)]))/(2*h) for i in range(4)]
    # kinetic from R reduction: ds6 = A_a e^{x_a} (2 dims each): L=R -1/2 K; K_ab= (1/4)*2*2*delta... : sum over 6 dirs of (dx/2)^2 + (1/3)(sum dx/2)^2
    K=mp.matrix(n,n)
    for i in range(3):
        for j in range(3): K[i,j]=(2*mp.mpf(1)/4*(1 if i==j else 0)+mp.mpf(1)/3)*1
    # L = R - K_ab dx dx - V  ->  2K x''=V' ; 3-form: C = xi*psit/4: |dC4|^2/2 kinetic : (1/2)|psit|^2/16 (dxi)^2, |psit|^2=4/(V0)
    K[3,3]=mp.mpf(1)/2*4/(V0*16)
    L2=24/sum((f[i]/A[i])**2 for i in range(3))
    M=mp.inverse(2*K)*H*L2
    E=sorted(mp.re(e) for e in mp.eig(M,left=False,right=False))
    S=H[:3,:3]-H[:3,3]*H[3,:3]/H[3,3]
    M3=mp.inverse(2*K[:3,:3])*S*L2
    E3=sorted(mp.re(e) for e in mp.eig(M3,left=False,right=False))
    return A,max(abs(q) for q in grad),E,E3
for u in ('8','13.729','58.271','59.287','64.6','64.8','161.4','161.6','66','70','90','130','9.7','9.8','11','385.97','1e9'):
    A,g,E,E3=masses(u); print(u,mp.nstr(g,3),[mp.nstr(e,7) for e in E],'three, xi eliminated (=2610.08939)',[mp.nstr(e,7) for e in E3])
for s1,s2 in ((2.87736,6.65331),(3.55091,6.34568)):
    B=[1/mp.mpf(s1),1/mp.mpf(s2),mp.mpf(1)];t=sum(B);B=[b/t for b in B];e2=B[0]*B[1]+B[0]*B[2]+B[1]*B[2]
    print([mp.nstr(r,7) for r in mp.polyroots([4*e2-1,8,2048*e2-720])], [mp.nstr(b,6) for b in B])
