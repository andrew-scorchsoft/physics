import itertools
import sympy as s
pairs=list(itertools.combinations(range(4),2))
a,b,c,d,e,f=s.symbols('a b c d e f') # 12,13,14,23,24,34
B=(a,b,c,d,e,f)
G=s.groebner([a*f-b*e+c*d],*B,order='lex')
def red(expr):return G.reduce(s.expand(expr))[1]
def swap(expr,i,j):
    p=list(range(4));p[i],p[j]=p[j],p[i]
    m={}
    for z,(k,l) in zip(B,pairs):
        v,w=p[k],p[l];m[z]=B[pairs.index((min(v,w),max(v,w)))]*(1 if v<w else -1)
    return expr.xreplace(m)
def rank(polys):
    ps=[s.Poly(red(x),*B) for x in polys]
    mon=sorted({m for p in ps for m,_ in p.terms()})
    return s.Matrix([[p.coeff_monomial(m) for m in mon] for p in ps]).rank()
out=[]
for m in range(5):
    target=(2,2,m,4-m)
    terms=[]
    for e0 in itertools.product(range(5),repeat=6):
        if sum(e0)!=4:continue
        counts=[sum(n for n,(i,j) in zip(e0,pairs) if v in (i,j)) for v in range(4)]
        if tuple(counts)==target:terms.append(s.prod(z**k for z,k in zip(B,e0)))
    syms=[red(x+swap(x,0,1)) for x in terms]
    if m==2:syms=[red(x+swap(x,2,3)) for x in syms]
    out.append(rank(syms))
    print('spectator occupancy',m,'raw',len(terms),'Pluecker rank',rank(terms),'symmetric rank',out[-1])
assert out==[1,1,2,1,1]
X=b*b*d*e;Y=b*c*d*d;Z=a*b*d*f
assert red(Z-X+Y)==0
assert red(swap(X+Y,0,1)-(X+Y))==0
p=a*f;q=b*e;r=c*d
basis=[p*p,(q+r)**2]
assert rank(basis)==2
for z in basis:
    for i,j in [(0,1),(2,3)]:assert red(swap(z,i,j)-z)==0
assert red(swap(b*b*d*d,0,1)-b*b*d*d)==0
print('All parallel polynomial basis and symmetry checks pass.')
