from fractions import Fraction as F
def m(A,B):
 a,b,c,d=A; e,f,g,h=B
 return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def f(A):return tuple(map(F,A))
def inv(A):
 a,b,c,d=A;return(d,-b,-c,a)
def same(A,B):
 return all(A[i]*B[j]==A[j]*B[i] for i in range(4) for j in range(4))
def detp(a,b):return a[0]*b[1]-a[1]*b[0]
S=f((0,-1,1,0));U=f((0,1,-1,0))
def cubic(a):return(f((2,0,1,2*a)),f((1,2*a,-1,2*a)),f((1,-2*a,2,0)))
def pars(a):
 return(F(16*a*a,(4*a*a+1)**2), F(4*a*a+1,a*(4*a*a-1)), F(1,a*(4*a*a-1)))
def quart(a,x):
 x0,R,d=pars(a);s=d*(1-2*x)/(1-2*x0)
 aa=[R*x,R*x*(1-x),R*(1-x),R]
 bb=[R/2+s,R*(2*x-1)/2-s,-R/2+s,-R/2-s]
 q=[(a0+z*b,z,b,F(1)) for a0,z,b in zip(aa,[F(0),x,F(1),F(0)],bb)]
 q[3]=m(U,q[3]);return q
def direct_left(a):
 f1,f2,f3=cubic(a);G=m(m(f2,S),inv(f2)); z4=G[0]/G[2];T=(F(1),-z4,F(1),F(0))
 return[m(m(T,G),f3),m(m(T,G),f1),m(T,f3),m(T,f1)]
def edge(a,i,x):
 q=quart(a,x);f1,f2,f3=cubic(a);G=m(m(q[0],S),inv(f2))
 ms=[None]*5;ms[i]=m(G,f3);ms[(i+1)%5]=m(G,f1)
 for j in range(1,4):ms[(i+1+j)%5]=q[j]
 h=[(z[1],z[3]) for z in ms];A,B,C=h[0],h[1],h[3];Bc=detp(B,C);Ba=detp(B,A)
 N=(A[1]*Bc,-A[0]*Bc,C[1]*Ba,-C[0]*Ba)
 return [m(N,z) for z in ms]
count=0
for a in (3,4,5,8,12,20):
 x0,R,d=pars(a)
 assert R/(1-R/2-d)<F(1,2)
 assert all(same(B,C) for B,C in zip(quart(a,x0),direct_left(a)))
 for x in (x0,F(1,3),F(1,2),F(2,3),1-x0):
  C=(F(1),-x,F(1),F(0));cir=[m(C,z) for z in quart(a,x)]
  cir=cir[1:]+cir[:1]
  assert all(same(B,C) for B,C in zip(cir,quart(a,1-x)))
  count+=4
 for i in range(5):
  right=edge(a,i,1-x0);left=edge(a,(i+2)%5,x0)
  assert all(same(B,C) for B,C in zip(right,left)), (a,i,right,left)
  count+=5
print('exact endpoint, cyclic, corner local map matches:',count)
