import sys
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'claim2.py')).read().split("rnd.seed(77)")[0])
rnd.seed(9)
def compN4(K,I):
    M=M4(K,[c[0] for c in comps]);T=[comps[r][1]*Z(rot(K,[(i+r)%6 for i in range(6)]))%P for r in range(6)]
    m=M4(K,[I])[0];N,_=leftnull(M+[m])   # relations among 7 rows
    n=next(v for v in N if v[6]%P);return -sum(x*y for x,y in zip(n[:6],T))*inv(n[6])%P
Rv=[5,4,3,2,1,0]
I=[tuple(sorted(5-i for i in J)) for J in I0];sg=1
for J in I0:sg*=psign([5-i for i in J])
ok=[];oo=[]
for _ in range(4):
    K=genkin();ok.append((sg*compN4(K,I)-Z(rot(K,Rv)))%P==0)
    Ks=swapK(K) if 'swapK' in globals() else Kin(K.lt,K.la)
    odd=lambda F:(F(K)-F(Ks))%P
    oo.append((odd(lambda q:sg*compN4(q,I))-odd(lambda q:Z(rot(q,Rv))))%P==0)
print('label',o.lab,'N=4 part reflection symmetric:',ok,' its odd part:',oo)
