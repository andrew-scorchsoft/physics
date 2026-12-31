# Mechanical check of the tree coefficients used in crossing.py, from the same tensors as the SUSY solver.
from susy import *; from itertools import permutations
def sgn(p): return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def Mdict(m):
    d={}
    for (I0,a,b),v in m.T3.items(): d.setdefault(I0,{})[(a,b)]=v
    return d
def exch(D,pairs,idx):   # integrate S=K x x' + ..: S_eff = -(1/(2)) sum prop[I,J] (1/2 psiM_I psi)(1/2 psi M_J psi); coefficient of psi_i1 psi_i2 psi_i3 psi_i4
    r=0
    for I0,J0,pr in pairs:
        for p in permutations(range(4)):
            r+=sgn(p)*pr*D.get(I0,{}).get((idx[p[0]],idx[p[1]]),0)*D.get(J0,{}).get((idx[p[2]],idx[p[3]]),0)
    return (-r*inv(8))%P
def test(c1,c2,c3,m_,n1,n2,C,h=7):
    k=3; m=Model(k,c1,c2,c3,m_,n1,n2,C,1); D=Mdict(m); R=range(k)
    kchi=8*C*h; kw=h; ka=2*h
    chi=[(m.X(M,i,j),m.X(M,j,i),inv(kchi)) for M in range(4,10) for i in R for j in R]
    a=[(m.X(M,i,j),m.X(M,j,i),inv(ka)) for M in range(4) for i in R for j in R]
    w=[z for d in(0,1) for i in R for z in((m.w(d,i),m.wb(d,i),inv(kw)),(m.wb(d,i),m.w(d,i),inv(kw)))]
    mix=[m.mb(0,0),m.L(0,0,0,1),m.L(1,1,1,2),m.mu(1,2)]
    adj=[m.L(0,0,0,1),m.L(1,1,1,2),m.T(0,1,2,0),m.T(1,0,0,0)]
    s=lambda x:x if x<P//2 else x-P
    return exch(D,chi,mix)==exch(D,w,mix)!=0, exch(D,chi,adj)==exch(D,a,adj)!=0
C=3
print("printed-C10 action, notebook colour rows  (mixed crossing, adjoint crossing):",test(-I*C,I,I,-2*I,I,I,C))
print("C10->-C10:",test(I*C,-I,-I,-2*I,I,I,C)); print("transverse flip:",test(I*C,-I,I,-2*I,I,I,C))
print("literal (4.11), s=t=1:",test(-C,-1,-1,-2*I,I,I,C)," (s,t)=(1,-1):",test(C,-1,-1,-2*I,I,-I,C))
