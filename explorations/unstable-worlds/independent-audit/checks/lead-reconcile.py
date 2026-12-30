# Settle two disagreements between blind agents, from the formulae printed in 2610.08939.
from mpmath import *
mp.dps=30
def al(s1,s2,R=mpf(1)): return R**2/s1,R**2/s2,R**2
def fl2(a,b,c):  # their eq. fi-sol, R^4 stripped: f_a^2 = q/(R^4)
    q1=2*a/(3*b*c)*(b*b-5*a*a+c*c-6*b*c+12*a*(b+c)); q2=2*b/(3*a*c)*(a*a-5*b*b+c*c-6*a*c+12*b*(a+c)); return q1,q2
def q3(a,b,c): return (5*(a**4+b**4)-(12*a*a+12*b*b+2*a*b)*a*b-6*(2*a**3+2*b**3-(a+b)*a*b)*c-6*a*b*c*c+12*(a+b)*c**3-5*c**4)/(3*a*b*c)
def Sig(s1,s2):
    A=al(s1,s2); e1=sum(A); e2=A[0]*A[1]+A[0]*A[2]+A[1]*A[2]; e3=A[0]*A[1]*A[2]
    return -(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-mpf(4)/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
def fs(s1,s2):
    A=al(s1,s2); q1,q2=fl2(*A); f1=sqrt(max(q1,0)); f2=sqrt(max(q2,0)); 
    return f1, f2*(sign(q3(*A)) or 1)
def rho1(s1,s2):
    A=al(s1,s2); f1,f2=fs(s1,s2); L2=24/((f1+f2)**2/A[2]**2+f2**2/A[1]**2+f1**2/A[0]**2)
    return sqrt(L2)*f1/(4*min(A[0],A[1]+A[2]))
for g in [(2.877,6.653),(3.551,6.346)]:
    p=findroot(lambda x,y:[Sig(x,y),rho1(x,y)-1],g); print('Sigma=0, rho_S1=1 at',nstr(p.T,14))
# their potential, fluxes n fixed, G harmonic
def ns(s1,s2,R,f1,f2):
    a,b,c=al(s1,s2,R); r=R*R; return r*(b*c/a*f1+a*b/c*(f1+f2)), r*(a*c/b*f2+a*b/c*(f1+f2))
def V(s1,s2,R,n1,n2):
    a,b,c=al(s1,s2,R); r=R*R
    M=matrix([[r*(b*c/a+a*b/c),r*a*b/c],[r*a*b/c,r*(a*c/b+a*b/c)]]); f=lu_solve(M,matrix([n1,n2])); f1,f2=f
    R6=2*((a*a-b*b-c*c+6*b*c)+(b*b-a*a-c*c+6*a*c)+(c*c-a*a-b*b+6*a*b))/(a*b*c)
    G2=r*r*(f1**2/a**2+f2**2/b**2+(f1+f2)**2/c**2)
    return (-R6+G2/2)*R**-4*(s1*s2)**(mpf(2)/3)
K=matrix([[5,2,-18],[2,5,-18],[-18,-18,108]])/3
for nm,s in [('(2,2)',(2,2)),('(4,4)',(4,4)),('p1',(mpf('2.87736498483033'),mpf('6.65331412229072'))),('p2',(mpf('3.55091105356851'),mpf('6.34567957803825')))]:
    s=[mpf(x) for x in s]; f=fs(*s); n=ns(s[0],s[1],mpf(1),*f); x0=[log(s[0]),log(s[1]),mpf(0)]
    F=lambda x,y,z: V(exp(x),exp(y),exp(z),*n)
    gr=[diff(F,x0,tuple(int(i==k) for i in range(3))) for k in range(3)]
    H=matrix(3); 
    for i in range(3):
        for j in range(3):
            d=[0,0,0]; d[i]+=1; d[j]+=1; H[i,j]=diff(F,x0,tuple(d))
    E=eig(K**-1*H,left=False,right=False); L2=-12/F(*x0)
    print(nm,'grad',nstr(max(map(abs,gr)),3),'L2 (Einstein frame, R=1)',nstr(L2,8),'3-scalar m2L2',[nstr(re(e*L2),7) for e in sorted(E,key=re)])
