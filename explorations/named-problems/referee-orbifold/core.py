# Independent referee code. Exact lattice data, Q8 lifts of phases.
from fractions import Fraction as F
import itertools, ast, re
import numpy as np, sympy as sp
P='q8_model_input.txt'
L=open(P).read().split('\n')
B=sp.Matrix([[sp.Rational(s) for s in r.split(',')] for r in re.findall(r'\[([^\[\]]+)\]',L[1])]).T  # lists are the basis vectors
Mi=sp.Matrix(ast.literal_eval(L[2].split('=')[1].strip())); Mj=sp.Matrix(ast.literal_eval(L[3].split('=')[1].strip()))
eta=sp.diag(sp.Matrix([[0,1],[1,0]]),*([1]*4),*([-1]*4))
G=B.T*eta*B
E=sp.zeros(10)               # E+E^T=G, lambda^T E lambda = norm/2
for a in range(10):
    for b in range(a+1): E[a,b]=G[a,b] if a>b else G[a,a]/2
En=np.array(E.tolist(),dtype=object)
def ph_files():
    r=[]
    for l in L[4:]:
        q=re.findall(r'\[([^\]]+)\]',l)
        if len(q)==2: r.append(tuple([F(s.strip().strip("'")) for s in t.split(',')] for t in q))
    return r
class Lift:
    """e_l -> exp(2 pi i s(l)) e_{M l};  s fixed by value a on basis vectors; e_a e_b=(-1)^{a^T E b} e_{a+b}"""
    def __init__(s,M,a):
        s.M=np.array(M.tolist() if hasattr(M,'tolist') else M,dtype=object); s.a=[F(x)%1 for x in a]
        A=s.M.T.dot(En).dot(s.M)-En; s.A=np.vectorize(lambda t:int(t)%2)(A)
        assert (s.A==s.A.T).all() and all(s.A[i,i]==0 for i in range(10))
    def s(s,l):
        t=sum(int(l[i])*s.a[i] for i in range(10)); q=sum(int(s.A[i,j])*int(l[i])*int(l[j]) for i in range(10) for j in range(i))
        return (t+F(q%2,2))%1
    def __mul__(g,h):     # (g h)(e_l)=g(h(e_l))
        I=np.eye(10,dtype=int).astype(object)
        return Lift(g.M.dot(h.M),[h.s(I[i])+g.s(h.M[:,i]) for i in range(10)])
    def same(g,h): return (g.M==h.M).all() and g.a==h.a
one=Lift(np.eye(10,dtype=int).astype(object),[0]*10)
if __name__=='__main__':
    print('det G',G.det(),'even',all(G[i,i]%2==0 for i in range(10)),'integral',all(x.is_integer for x in G))
    for n,M in (('i',Mi),('j',Mj)):
        print(n,'isometry',M.T*G*M==G); R=B*M*B.inv(); sp.pprint(R)
    m1=Mi*Mi
    print('i2=j2',Mi**2==Mj**2,'i4=1',Mi**4==sp.eye(10),'iji^-1=j^-1',Mi*Mj==Mj.inv()*Mi, 'i2!=1',m1!=sp.eye(10))
    for ai,aj in ph_files():
        i=Lift(Mi,ai); j=Lift(Mj,aj)
        print('lift closes to Q8: i^4=1',(i*i*i*i).same(one),'i2=j2',(i*i).same(j*j),'iji=j',(i*j*i).same(j))
