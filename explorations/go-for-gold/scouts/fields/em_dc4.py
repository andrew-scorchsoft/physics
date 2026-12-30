"""4-pt check: photon amplitude of pure Einstein-Maxwell from (gluino amplitude)^2 by KLT. EM: graviton exchange in t and u only."""
import numpy as np
r=np.random.default_rng(1)
def two(a,b): return a[0]*b[1]-a[1]*b[0]
lam=[r.normal(size=2)+1j*r.normal(size=2) for _ in range(4)];lt=[r.normal(size=2)+1j*r.normal(size=2) for _ in range(2)]
P=sum(np.outer(lam[i],lt[i]) for i in(0,1)); d=two(lam[2],lam[3])
lt.append(-(P[0]*lam[3][1]-P[1]*lam[3][0])/d);lt.append((P[0]*lam[2][1]-P[1]*lam[2][0])/d)
a=lambda i,j:two(lam[i-1],lam[j-1]);b=lambda i,j:two(lt[i-1],lt[j-1])
s,t,u=[a(1,2)*b(2,1),a(2,3)*b(3,2),a(1,3)*b(3,1)]
A1=a(1,2)**3*a(3,4)/(a(1,2)*a(2,3)*a(3,4)*a(4,1));A2=a(1,2)**3*a(4,3)/(a(1,2)*a(2,4)*a(4,3)*a(3,1))
print("s+t+u",abs(s+t+u)); print("ratio KLT/EM (should be a pure sign):",s*A1*A2/(a(1,2)**2*b(3,4)**2*(1/t+1/u)))
