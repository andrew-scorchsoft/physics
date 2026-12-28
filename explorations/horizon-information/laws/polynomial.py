from fractions import Fraction as F
def G(q):
    v={}
    for n,t in q.items():
        v[n+1]=v.get(n+1,0)+F(n,2)*t
        v[n+2]=v.get(n+2,0)-F((n+1)**2,2*n+4)*t
    return v
def Q(q):
    return sum(a*b*F((n+1)*(m+1),4*(n+m+1)*(n+m+2))
               for n,a in q.items() for m,b in q.items())
q={2:F(-1,2)}
h=F(1,3)
loss=F(0)
for i in range(30):
    z=G(q)
    loss += h**4 * Q(G(z)) / 4
    for n,v in z.items(): q[n]=q.get(n,0)+h*v
    for n,v in G(z).items(): q[n]=q.get(n,0)+h*h*v/2
assert Q(q)<F(58,10000)

from math import comb as C
def bern(q,a,b):
    n=max(q)
    t=[sum(q.get(i,0)*C(i,j)*a**(i-j)*(b-a)**j for i in range(j,n+1))/C(n,j) for j in range(n+1)]
    return [sum(t[j]*C(i,j) for j in range(i+1)) for i in range(n+1)]
r=bern(q,F(1,4),F(1,2))
assert min(r)>F(-23,100) and max(r)<F(-11,100) and abs(r[-1])<F(112,1000)
assert max(bern({n-1:n*v for n,v in q.items()},F(0),F(1,4)))<=0
T=sum(a*b*(F(i*j,2*(i+j+1))+F(1-i*j,4*(i+j+2)))/2**(i+j+2)
      for i,a in q.items() for j,b in q.items())
assert T>F(4733,10**6)
print("upper",float(Q(q)))
# log(2) = sum_{i>=1} (1/2)^i/i; majorise the remaining geometric tail.
log_upper = sum(F(1, i*2**i) for i in range(1,30))+F(1, 30*2**29)
leak = F(23,100)**2*(log_upper-F(5,8))/16+F(112,1000)**2/32
assert F(23,100)**2*2 < F(23+11,100)**2
assert T-leak-loss>F(41,10000)
print("lower",float(T-leak-loss), "polynomial penalty",float(loss))
