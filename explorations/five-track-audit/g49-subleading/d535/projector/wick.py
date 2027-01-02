"""Literal free-field Wick engine for the D531 four-open lower disk (module, no claims by itself).

Every correlator is a sum of ordered lists of elementary tokens.  mu sits at infinity (its c, phi charge
and matter factors stripped as r->infinity).  Contractions: b(w)c(z)~1/(w-z), eta(w)xi(z)~1/(w-z).
J, O, M=e^{-phi/2}Delta-bar Theta are odd; Y_d=d(xi)e^{-2phi}; X is even.
PCO branches: X = c dxi  - (1/4)(d_a+2d_A) eta(A) b(a) e^{2phi}(a)|_{A=a}  - (1/2)e^phi G.
"""
import numpy as np, itertools, os, sys
RDT=np.longdouble; CDT=np.clongdouble
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'..','..','d531'))
import check_raised_lower as D531

class MD:
    """nilpotent numbers in eps1,eps2 (eps_i^2=0): components 1,e1,e2,e1e2."""
    __array_priority__=10000
    def __init__(s,*c): s.c=c
    @staticmethod
    def of(x): return x if isinstance(x,MD) else MD(x,0,0,0)
    def __add__(s,o): o=MD.of(o); return MD(*[x+y for x,y in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return MD(*[-x for x in s.c])
    def __sub__(s,o): return s+(-MD.of(o))
    def __rsub__(s,o): return MD.of(o)+(-s)
    def __mul__(s,o):
        a,b,c,d=s.c; e,f,g,h=MD.of(o).c
        return MD(a*e,a*f+b*e,a*g+c*e,a*h+b*g+c*f+d*e)
    __rmul__=__mul__
    def inv(s):
        a,b,c,d=s.c; i=1/a
        return MD(i,-b*i*i,-c*i*i,(2*b*c*i-d)*i*i)
    def __truediv__(s,o): return s*MD.of(o).inv()
    def __rtruediv__(s,o): return MD.of(o)*s.inv()
    def __pow__(s,n):
        if n<0: return (s.inv())**(-n)
        r=MD(1,0,0,0)
        for _ in range(n): r=r*s
        return r

def perm_sign(keys):
    s=1
    for i in range(len(keys)):
        for j in range(i+1,len(keys)):
            if keys[i]>keys[j]: s=-s
    return s

RANK={'b':0,'c':1,'e':2,'x':3,'J':4,'O':5,'M':6}
def value(tokens):
    """tokens: ('b',w) ('c',z,tag) ('e',w) ('dx',z) ('Xi',u,v) ('J',z) ('O',x) ('M',) ('p2',a) ('m2',y) ('G',a)."""
    odd=[t for t in tokens if t[0] not in('p2','m2','G')]
    kind=lambda t:'x' if t[0] in('dx','Xi') else t[0]
    sgn=perm_sign([RANK[kind(t)] for t in odd])   # stable: equal ranks keep their order
    bs=[t[1] for t in tokens if t[0]=='b']; cs=[t for t in tokens if t[0]=='c']
    es=[t[1] for t in tokens if t[0]=='e']; xs=[t for t in tokens if t[0] in('dx','Xi')]
    if len(cs)-len(bs)!=3 or len(es)!=len(xs): return None
    Js=[t[1] for t in tokens if t[0]=='J']; Os=[t[1] for t in tokens if t[0]=='O']
    p2=[t[1] for t in tokens if t[0]=='p2']; m2=[t[1] for t in tokens if t[0]=='m2']; Gs=[t[1] for t in tokens if t[0]=='G']
    if 2*len(p2)-2*len(m2)+len(Gs)-2!=-2: return None      # J,O,M carry -2 ; total -2
    assert len(Js)==1 and len(Os)==1
    z,x=Js[0],Os[0]; r=MD(1,0,0,0)*sgn
    for i in range(len(bs)):
        for j in range(i+1,len(bs)): r=r*(bs[i]-bs[j])
        for c in cs:
            if c[2]!='inf': r=r/(bs[i]-c[1])
    for i in range(len(cs)):
        for j in range(i+1,len(cs)):
            if 'inf' in(cs[i][2],cs[j][2]): continue
            r=r*(-1) if cs[i][2]=='D' and cs[j][2]=='D' else r*(cs[i][1]-cs[j][1])
    # eta-xi small-Hilbert determinant
    n=len(es)
    def con(e,t): return 1/((e-t[1])**2) if t[0]=='dx' else 1/(e-t[1])-1/(e-t[2])
    M=[[con(e,t) for t in xs] for e in es]; det=MD(0,0,0,0)
    for p in itertools.permutations(range(n)):
        q=MD(1,0,0,0)*perm_sign(p)
        for i in range(n): q=q*M[i][p[i]]
        det=det+q
    r=r*det*(-1)**(n*(n-1)//2)
    # phi/spin/twist. J,O base 1/(z-x); a charge +-2 exponential is normalised so that e^{2phi}e^{-2phi}->1
    r=r/(z-x)
    for a in p2: r=r*(a-z)*(a-x)**2
    for y in m2: r=r/((y-z)*(y-x)**2)
    for i in range(len(p2)):
        for j in range(i+1,len(p2)): r=r*(p2[i]-p2[j])**(-4)
        for y in m2: r=r*(p2[i]-y)**4
    for i in range(len(m2)):
        for j in range(i+1,len(m2)): r=r*(m2[i]-m2[j])**(-4)
    if Gs:
        a,p=Gs
        # sign of the GG block relative to e^{+-2phi}: fixed by X(a)X(p) OPE regularity (checked in scripts)
        r=r*(4*((p-z)+(a-z))*(a-x)*(p-x)+(p-z)*(a-x)**2+(a-z)*(p-x)**2)/(a-p)**4*GGSIGN
        for g in Gs:
            for s in p2: r=r*(g-s)**(-2)
            for y in m2: r=r*(g-y)**2
    return r
GGSIGN=-1

def pco_terms(a,k,va):
    """branches of X(a); k = nilpotent slot (0/1/None)."""
    return ('X',a,va)
def expand(ops,vel=None):
    """ops: list of items, each ('X',a,va) or a token list; c tokens are ('c',pos,tag,velocity).
    vel=None: zero-form.  Otherwise insert the antighost B-hat at the far left (positive-coordinate descent)."""
    Xs=[i for i,o in enumerate(ops) if o[0]=='X']; tot=0
    for br in itertools.product('tnm',repeat=len(Xs)):
        nt=br.count('t'); nm=br.count('m')
        if nm not in(0,2) or nt>2: continue
        toks=[];coef=1;slot=0;bi=0
        for o in ops:
            if o[0]=='X':
                a,va=o[1],o[2]; b=br[bi]; bi+=1
                if b=='t':
                    e=[0,0,0,0]; e[1+slot]=1; eps=MD(*e); slot+=1
                    toks+=[('e',a+2*eps),('b',a+eps),('p2',a+eps)]; coef*=RDT(-1)/4
                elif b=='n': toks+=[('c',a,'',va),('dx',a)]
                else: toks+=[('G',a)]; coef*=RDT(-1)/2
            else: toks+=o
        if vel is None: lists=[(1,toks)]
        else:
            lists=[];par=0
            for i,t in enumerate(toks):
                if t[0]=='c' and t[3] is not None:
                    lists.append(((-1)**par*t[3],toks[:i]+toks[i+1:]))
                if t[0] not in('p2','m2','G'): par+=1
        for w,tl in lists:
            v=value(tl)
            if v is None: continue
            comp=[0,1,3][slot] if slot!=1 else 1
            tot=tot+coef*w*v.c[comp]
    return tot

# ---- the four-open ordered word; D at 0, mu at infinity.  For both words the operator order is D,Y,A,mu
# up to even permutations of states (Y, V, W, mu are even, D is odd).
def Dtok(dlog): return [('c',0,'D',None),('c',0,'D',dlog),('e',0)]   # B-hat on c dc at v(0)=0 : v'(0) on the second c
def Ytok(y,dy): return [('c',y,'',dy),('dx',y),('m2',y)]
MU=[('c',None,'inf',None),('M',)]
