"""Which p=0 classes can gamma^n F^m source?  Exact characters of SU(2)L x SU(2)R x SU(4)."""
from collections import Counter
from itertools import combinations_with_replacement as cwr
import sys
H=(3,1,-1,-3)
four=[tuple([2*(i==j)-0.5 for j in range(4)]) for i in range(4)]  # weights sum 0 (x2)
def rep(L,R,S): return Counter((a,b)+s for a in L for b in R for s in S)
neg=lambda S:[tuple(-x for x in s) for s in S]
zero=[(0,)*4]; add=lambda a,b: tuple(x+y for x,y in zip(a,b))
six=[add(four[i],four[j]) for i in range(4) for j in range(i)]
one=(0,); two=(1,-1)
gamma=rep(one,two,four)
F=rep(one,(2,0,-2),zero)
def sym(c,n):
    l=list(c.elements()); r=Counter()
    for t in cwr(range(len(l)),n):
        w=(0,)*6
        for i in t: w=add(w,l[i])
        r[w]+=1
    return r
def ten(a,b):
    r=Counter()
    for x,i in a.items():
        for y,j in b.items(): r[add(x,y)]+=i*j
    return r
pos=lambda w:(w[0]>=0 and w[1]>=0 and all(w[i]>=w[i+1] for i in range(2,5)))
# multiplicity of irrep with highest weight hw via Weyl numerator
from itertools import permutations
def perm_sign(p):
    s=1
    for i in range(4):
        for j in range(i): s*= -1 if p[j]>p[i] else 1
    return s
def mult(c,hw):
    rho=(1,1)+tuple(3-2*i for i in range(4))   # x2 convention for su(2): weight=2m; su4 weights are x2
    t=add(hw,rho); tot=0
    for a in (1,-1):
        for b in (1,-1):
            for p in permutations(range(4)):
                w=(a*t[0],b*t[1])+tuple(t[2+p[i]] for i in range(4))
                # coefficient extraction: m(hw)=sum_w sgn(w) c(hw+rho-w rho)
                wr=(a*rho[0],b*rho[1])+tuple(rho[2+p[i]] for i in range(4))
                tot+=a*b*perm_sign(p)*c.get(tuple(x-y for x,y in zip(t,wr)),0)
    return tot
hw={'singlet':(0,0)+(0,)*4,'A(2,2;1)':(1,1)+(0,)*4,'phi(1,1;6)':(0,0)+(1,1,-1,-1),
    'gaugino(1,2;4)':(0,1)+four[0],'gaugino(2,1;4bar)':(1,0)+tuple(-x for x in four[3])}
assert mult(gamma,hw['gaugino(1,2;4)'])==1
# D3 disk source [Lambda^n F^m]_o has open ghost number 2-n
classes={2:['A(2,2;1)','phi(1,1;6)','gaugino(1,2;4)','gaugino(2,1;4bar)'],1:['A(2,2;1)','phi(1,1;6)','gaugino(1,2;4)','gaugino(2,1;4bar)'],0:['singlet']}
allowed={}
for n in range(5):
    for m in range(5):
        G=2-n
        if G not in classes: continue
        c=ten(sym(gamma,n),sym(F,m)) if n or m else Counter({(0,)*6:1})
        for cl in classes[G]:
            ferm='gaugino' in cl
            if ferm!=(n%2==1): continue
            k=mult(c,hw[cl])
            if k: allowed[(n,m,cl)]=k
print('D3 open p=0 cohomology classes allowed by Spin(4)xSU(4):',allowed)
assert set(k[0] for k in allowed)=={1} and all(k[2]=='gaugino(1,2;4)' for k in allowed)
assert (1,1,'gaugino(1,2;4)') in allowed
# closed sphere source [Lambda^n]_c ghost number 3-n: n=2 -> two ten-vectors, n=3 -> G=0 only NSNS singlet (wrong statistics), n>=4 none
s2=sym(gamma,2)
print('closed gamma^2: (2,2;1):',mult(s2,hw['A(2,2;1)']),' (1,1;6):',mult(s2,hw['phi(1,1;6)']),' singlet:',mult(s2,hw['singlet']))
assert mult(s2,hw['A(2,2;1)'])==0 and mult(s2,hw['phi(1,1;6)'])==1
# weights of the allowed classes, relative to leading gamma F (gamma -1/2, F 2, each extra boundary on D3: +4)
for (n,m,cl) in sorted(allowed): print('gamma F^%d: weight relative to gamma F = %+d'%(m,2*m-2), '(Omega(-1)^{F_L}: F odd => even m forbidden)' if m%2==0 else '')
print('gamma g (D3 annulus, m=0): relative weight +2, same twist parity as m even => forbidden if vertices are twist symmetric')
