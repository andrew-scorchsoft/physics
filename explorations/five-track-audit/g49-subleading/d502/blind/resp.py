"""Exact response functional. Output: for each order F^(2j), dict power m of rho-> rational coefficient, and integrated value.
Integral measure: rho^2 drho * (angular average) * exp(-rho^2/2+rho f_z), g=1."""
from alg import *
from math import factorial
NAMEe=EV; NAMEo=OD
half=Fraction(1,2)
def wick(ferm):
    """list of names -> dict{(n2rho_half power, gpow, chi tuple):coef}; recursion <psi1 psi_j>"""
    if not ferm: return {(0,0,()):Fraction(1)}
    a=ferm[0]; out=defaultdict(Fraction)
    for j in range(1,len(ferm)):
        t=prop(a,ferm[j])
        if t is None: continue
        r0,g0,ch,co=t
        for (r,g,c2),v in wick(ferm[1:j]+ferm[j+1:]).items():
            out[(r+r0,g+g0,tuple(sorted(c2+ch)))]+=v*co*(-1)**(j-1)
    return out
def prop(a,b):
    """g*(K^-1)_{ab}: returns (power of sqrt rho, power g, chis, coef)"""
    def half_(a,b,s):
        if a[:2]=='l0' and b[0]=='m' and a[2]==b[1]: return (-1,1,(),s*half)
        if a[:2]=='l1' and b[0]=='n' and a[2]==b[1]: return (-1,1,(),s*half)
        if a[:2]=='l0' and b[:2]=='l1':
            A,B=int(a[2]),int(b[2])
            if A==B: return None
            return (-2,1,((min(A,B),max(A,B)),),s*(-half)*(1 if A<B else -1))
        return None
    return half_(a,b,1) or half_(b,a,-1)
def chiavg(chs):
    """<prod chi>: (power rho, power g, coef)"""
    n={p:chs.count(p) for p in PAIRS}; co=Fraction(1); k=0
    for p,q,s in (((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1)):
        if n[p]!=n[q]: return None
        co*=factorial(n[p])*Fraction(s,2)**n[p]; k+=n[p]
    return -k,k,co
def density(p):
    """poly -> dict{(b, j, l): coef}: rho^b f_z^j (f_perp^2)^l at g=1, for integrand -O0/g + A(V)"""
    out=defaultdict(Fraction)
    for (e,o),c in p.items():
        en=[EV[i] for i in e]; on=[OD[i] for i in o]
        if any(x[0]=='y' or x in('cs',) or x[:2] in('ms','ns','ls') for x in en): continue
        ferm=[x for x in on if x[0] in 'mnl']; rest=[x for x in on if x[0] not in 'mnl']
        co=Fraction(c); r2=0
        if rest:
            if len(rest)!=2 or rest[0]!='c' : continue
            if rest[1]=='ws0' or rest[1]=='bs1': co*=half; r2-=1
            else: continue   # other components: no contribution to A
            assert len(ferm)%2==0
        else: co=-co
        j=0;nf0=nf1=0; ch=(); z=False
        for x in en:
            if x=='w0': r2+=1
            elif x=='b1': r2+=1; co=-co
            elif x in('w1','b0'): z=True;break
            elif x[0]=='x': ch+=((int(x[1]),int(x[2])),)
            elif x=='F01': j+=1; co*=-half
            elif x=='F00': nf0+=1
            elif x=='F11': nf1+=1
            elif x=='g': pass
            else: raise ValueError(x)
        if z: continue
        for (r,g,c2),v in wick(ferm).items():
            t=chiavg(tuple(ch)+c2)
            if t is None: continue
            assert nf0==nf1,(name((e,o)))
            rr=r2+r+2*t[0]; assert rr%2==0
            out[(rr//2,j,nf0)]+=co*v*t[2]*Fraction(-1,4)**nf0
    return {k:v for k,v in out.items() if v}
def angavg(a,l): # <z^a (1-z^2)^l>
    if a%2: return Fraction(0)
    from math import comb
    return sum(Fraction((-1)**i*comb(l,i),a+2*i+1) for i in range(l+1))
def radial(p,nmax=3):
    """order f^(2n): {m:coef} with integrand rho^m e^{-rho^2/2}"""
    D=density(p); R=[defaultdict(Fraction) for _ in range(nmax+1)]
    for (b,j,l),c in D.items():
        for n in range(nmax+1):
            k=2*n-j-2*l
            if k<0: continue
            R[n][b+2+k]+=c*angavg(k+j,l)/factorial(k)
    return [{m:v for m,v in r.items() if v} for r in R]
def moment(m):
    """(rational, 'e'|'o'): m odd: rational; m even: times sqrt(pi/2)"""
    v=1
    for i in range(m-1,0,-2): v*=i
    return v
def response(p,nmax=3):
    """list over n of (odd part rational, even part rational coefficient of sqrt(pi/2), divergent dict)"""
    out=[]
    for r in radial(p,nmax):
        o=e=Fraction(0); dv={}
        for m,v in r.items():
            if m<0: dv[m]=v
            elif m%2: o+=v*moment(m)
            else: e+=v*moment(m)
        out.append((o,e,dv))
    return out
