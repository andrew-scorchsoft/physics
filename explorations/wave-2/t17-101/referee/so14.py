"""Own checks on SO(14,C): list of embeddings, exact families, irreducible multiplets."""
from weights import *
from itertools import combinations_with_replacement as cwr, product
import sympy as sp, random
from math import prod
a,b,w,y,q,r=sp.symbols('a b w y q r')
# (i) all 8-dim U: one weight from each pair; char must be an SL2^3 character: build from self-dual irreps
def wts(j,k,l,ch): return [ (m*a+n*b+t*w)/2+ch for m in range(-j+1,j,2) for n in range(-k+1,k,2) for t in range(-l+1,l,2)]
pieces=[]
for j,k,l in product(range(1,9),repeat=3):
    d=j*k*l
    par=(j-1)+(k-1)+(l-1)
    if d<=8 and par%2==0: pieces.append(((j,k,l,'orth'),d,lambda c,j=j,k=k,l=l:wts(j,k,l,0)))
    if 2*d<=8: pieces.append(((j,k,l,'+-c'),2*d,lambda c,j=j,k=k,l=l:wts(j,k,l,c)+wts(j,k,l,-c)))
good=[];n=0
syms=sp.symbols('c1:5')
def half1(ws):
    ws=[sp.expand(x) for x in ws]; out=[]
    if any(x==0 for x in ws): return None
    while ws:
        x=ws.pop(); ws.remove(sp.expand(-x)); out.append(x)
    return out
A2,k1,k2=sp.symbols('A2 k1 k2')
for m in range(1,5):
    for s in cwr(range(len(pieces)),m):
        if sum(pieces[i][1] for i in s)!=8: continue
        nm=[pieces[i][0] for i in s]
        if not any(x[2]>1 for x in nm) or not any(x[0]*x[1]>1 for x in nm): continue
        n+=1
        h=half1(sum((pieces[i][2](syms[t]) for t,i in enumerate(s)),[]))
        if h is None: continue
        p=prod(h); pb=p.subs({a:b,b:a},simultaneous=True)
        tgt=(a**2-b**2)*(w**2-4*y**2)
        # unknown k1,k2 and charges c: polynomial identity in a,b,w
        eqs=sp.Poly(sp.expand(k1*p+k2*pb-tgt),a,b,w).coeffs()
        cs=[x for x in syms if p.has(x)]
        G=sp.groebner(eqs,k1,k2,*cs,domain=sp.QQ.frac_field(y),order='grevlex')
        if G.exprs!=[1]: good.append((nm,[sp.factor(e) for e in G.exprs]))
print("U shapes tried",n)
for g in good: print("  allowed",g)
# (ii) exact half-spinors
def spinors(ws):  # ws integer weight tuples doubled later; returns S+ , S- with weights doubled*? 
    P={ (0,)*6:1}
    e=Counter({(0,)*6:1}); o=Counter()
    for v in ws:
        up=lambda c,s: Counter({tuple(x+s*z for x,z in zip(k,v)):m for k,m in c.items()})
        e,o=add(up(e,1),up(o,-1)),add(up(e,-1),up(o,1))
    return e,o     # weights are 2 x true (sum of +-v rather than +-v/2)
dbl=lambda c:Counter({tuple(2*x for x in k):v for k,v in c.items()})
col=[(0,0,1,0,0,-2),(0,0,-1,1,0,-2),(0,0,0,-1,0,-2)]; dw=[(0,0,0,0,1,3),(0,0,0,0,1,-3)]
cases={'usual':col+dw+[(1,1,0,0,0,0),(1,-1,0,0,0,0)],
 '2(2,1)':col+dw+[(1,0,0,0,0,0)]*2,'(2,1)x weak':col+dw+[(1,0,0,0,1,0),(1,0,0,0,-1,0)],
 '(2,1) charges c=5/6':col+dw+[(1,0,0,0,0,5),(1,0,0,0,0,-5)],
 'left-right':col+[(1,0,0,0,1,0),(1,0,0,0,-1,0),(0,1,0,0,0,3),(0,1,0,0,0,-3)],
 'planted wrong':col+[(1,0,0,0,1,0),(1,0,0,0,-1,0),(0,1,0,0,0,3),(0,1,0,0,0,-1)]}
F2=dbl(F)
for nme,ws in cases.items():
    out=[]
    for S in spinors(ws):
        d=unpaired(S); k0=next(iter(F2)); N=d[k0]//F2[k0]; out.append(N if d==scale(F2,N) else None)
    print("half-spinors",nme,out)
# (iii) irreducible multiplets: leading coefficient N = |k1 d2 +- k2 d1| (x2 in the usual case)
def dimD(l):
    m=len(l); L=[l[i]+m-1-i for i in range(m)]; R=[m-1-i for i in range(m)]
    return prod(sp.Rational(L[i]**2-L[j]**2,R[i]**2-R[j]**2) for i in range(m) for j in range(i+1,m))
def dimB(l):
    m=len(l); h=sp.Rational(1,2); L=[l[i]+m-i-h for i in range(m)]; R=[m-i-h for i in range(m)]
    return prod(L[i]/R[i] for i in range(m))*prod((L[i]**2-L[j]**2)/(R[i]**2-R[j]**2) for i in range(m) for j in range(i+1,m))
irr=[]
h=sp.Rational(1,2)
for base in (0,h):
    for t in product(range(0,4),repeat=7):
        if all(t[i]>=t[i+1] for i in range(6)):
            l=[x+base for x in t]; kk=dimB([x-h for x in l]) if l[-1]>0 else 0
            irr.append((int(dimD(l)),int(kk),base))
print("irreps",len(irr),"smallest",sorted(irr)[:7])
hit={}
for i,(d1,k1_,b1) in enumerate(irr):
    for d2,k2_,b2 in irr[i:]:
        for sg in (1,-1):
            N=abs(k1_*d2+sg*k2_*d1)
            if 0<N<10: hit.setdefault(N,[]).append((d1,d2))
print("leading coefficient between 1 and 9 for irreducible R x mu:",hit)
# (iv) span of s-s' in the left-right case
V1=[lambda x:abs(x[0]+x[3]),lambda x:abs(x[1]+x[3]),lambda x:abs(-x[0]-x[1]+x[3]),lambda x:abs(x[2]+x[4])/2,lambda x:abs(x[2]-x[4])/2,lambda x:abs(x[4]/2+3*x[3]/2),lambda x:abs(x[4]/2-3*x[3]/2)]
V2=V1[:3]+[lambda x:abs(x[4]),lambda x:0*x[4],lambda x:abs(x[2]/2+3*x[3]/2),lambda x:abs(x[2]/2-3*x[3]/2)]
rng=random.Random(5); rows=[]
for _ in range(60):
    x=[sp.Rational(rng.randint(-30,30)) for _ in range(5)]
    s=sorted([f(x) for f in V1],reverse=True); t=sorted([f(x) for f in V2],reverse=True); rows.append([p-q_ for p,q_ in zip(s,t)])
print("rank of s-s' in left-right case",sp.Matrix(rows).rank())
