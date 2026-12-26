# All phase lifts closing to exact Q8: linear system mod 1; classify modulo torus conjugation.
from core import *
from sympy.matrices.normalforms import smith_normal_form
import itertools, pickle
I=np.eye(10,dtype=int).astype(object)
def rel(ai,aj):
    i=Lift(Mi,ai); j=Lift(Mj,aj)
    a=i*i; b=j*j; c=i*j*i
    return [(x-y)%1 for x,y in zip(a.a,b.a)]+[(x-y)%1 for x,y in zip(c.a,j.a)]
z=[F(0)]*20
c0=rel(z[:10],z[10:])
A=[]                                    # integer matrix of linear part
D=1009
for k in range(20):
    e=list(z); e[k]=F(1,D); r=rel(e[:10],e[10:])
    col=[]
    for x,y in zip(r,c0):
        t=((x-y)%1)*D; assert t.denominator==1; t=int(t); col.append(t if t<D//2 else t-D)
    A.append(col)
A=np.array(A,dtype=object).T
from smith import smith
U,S,V=smith(A); d=[S[i,i] for i in range(20)]
print('Smith',d)
rhs=[sum(U[r,k]*(-c0[k]) for k in range(20))%1 for r in range(20)]
rank=sum(x!=0 for x in d); assert all(rhs[r]==0 for r in range(rank,20)),'no lift'
# solution y_r=(rhs_r+n)/d_r ; free part: zero (check it's torus conj)
sols=[]
for ns in itertools.product(*[range(abs(d[r])) for r in range(rank)]):
    y=[(rhs[r]+ns[r])/F(int(d[r])) for r in range(rank)]+[F(0)]*(20-rank)
    x=[sum(V[r,k]*y[k] for k in range(20))%1 for r in range(20)]
    assert all(t==0 for t in rel(x[:10],x[10:])); sols.append(x)
print('component group order',len(sols),'free dims',20-rank)
# torus conj: a_g -> a_g + (M_g^T-1) t ; dimension of image = rank
Tm=sp.Matrix.vstack(Mi.T-sp.eye(10),Mj.T-sp.eye(10)); print('dim torus conj orbits',Tm.rank())
pickle.dump(sols,open('ref_lifts.pkl','wb'))
