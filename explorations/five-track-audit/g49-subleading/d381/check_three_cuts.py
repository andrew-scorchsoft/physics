"""Rank certificate for THREE-CUTS. Only Python standard library needed."""
from itertools import combinations,product
from math import prod
P=1009

def sign(I):
    return (-1)**sum(x>y for i,x in enumerate(I) for y in I[i+1:])

def wedge(coeff,row):
    out={}
    for I,x in coeff.items():
        for j,y in enumerate(row):
            if y and j not in I:
                J=tuple(sorted((*I,j)))
                out[J]=(out.get(J,0)+sign((*I,j))*x*y)%P
    return out

lam=[[1,1],[1,-1]]
til=[[-2,-3],[-2,3]]
Q=[[1,0,1,0,1,1],[0,1,0,1,1,-1]]
R=[[2,3,0,0,1,0],[2,-3,0,0,0,1]]
def one(I):
    d={():1}
    for v in Q+[R[i] for i in I]:
        d=wedge(d,v)
    return d

tab={I:one(I) for n in range(3) for I in combinations(range(2),n)}

def gravitons(t):
    # q index 4 alpha+A, metric epsilon x n with n12=1 and n34=t.
    def star(I):
        J=[i^5 for i in I]
        K=tuple(i for i in range(8) if i not in J)
        value=sign(J+list(K))*prod((-1)**((i//4)+(i%2))*(1 if i%4<2 else t) for i in I)*pow(t,-2,P)
        return K,value%P
    eig=star(tuple(range(4)))[1]
    assert eig in [1,P-1]
    st={}
    for I in combinations(range(8),4):
        J,a=star(I)
        assert a*star(J)[1]%P==1
        st[I]=(J,eig*a%P)
    basis=[[(I,1),(J,st[J][1])] for I,(J,h) in st.items() if I<J or (I==J and h==1)]
    assert len(basis)==35
    return basis

cols=list(combinations(range(8),4))
subcols={}
for k,C in enumerate(cols):
    z=tuple(tuple(i%2 for i in C if i//2==r) for r in range(4))
    subcols.setdefault(tuple(map(len,z)),[]).append((k,z))

def add(row,I,J,K,m):
    L=[(i%4,i//4) for i in I]+[(i%4,i//4+2) for i in J]+[(i%4,i//4+4) for i in K]
    factor=sign(L)*m
    B=[tuple(sorted(t for u,t in L if u==i)) for i in range(4)]
    for k,z in subcols.get(tuple(len(x)-2 for x in B),[]):
        row[k]=(row.get(k,0)+factor*prod(tab[v].get(y,0) for v,y in zip(z,B)))%P

def echelon(row,basis):
    row={k:x for k,x in row.items() if x}
    while row:
        j=min(row)
        if j not in basis:
            scale=pow(row[j],-1,P)
            basis[j]={k:scale*x%P for k,x in row.items()}
            return
        factor=row[j]
        for k,x in basis[j].items():
            row[k]=(row.get(k,0)-factor*x)%P
            if not row[k]:
                del row[k]

def check():
    assert all((1 if i==j else 0) + ((3,5)[i] if i==j else 0)
               +sum(lam[k][i]*til[k][j] for k in range(2))==0
               for i in range(2) for j in range(2))
    dQ=[[1,0,3,0,-2,-2],[0,1,0,5,-3,3]]
    assert all(sum(a*b for a,b in zip(v,w))==0 for v in Q+R for w in dQ)
    basis={}
    K=(4,5,6,7)
    for G,H in product(gravitons(1),gravitons(15)):
        row={}
        for (I,a),(J,b) in product(G,H):
            add(row,I,J,K,a*b)
        echelon(row,basis)
    assert len(basis)==len(cols)==70
    print("Two graviton opposite-helicity photon projection rank 70 modulo",P)

if __name__=="__main__":
    check()
