"""Certificates from P(lam;m): real-root isolation of numerators (exact, via Arb-certified complex roots)."""
from charpoly import *
from flint import acb
P=[pol(l) for l in pickle.load(open('P.pkl','rb'))]
fctx.prec=300
def at(l): 
    s=fmpq_poly([0])
    for c in reversed(P): s=s*l+c
    return s
rt31=arb(31).sqrt()
I={'boomerang':(arb(2),18-2*rt31),'triangle':(18+2*rt31,arb(68))}
def sqfree(p): 
    return p//p.gcd(p.derivative())
def realroots(p):
    r=[]
    for z,m in p.complex_roots():
        if z.imag.contains(0): 
            r.append((z.real,m))
    return r
def roots_in(p,iv):
    lo,hi=iv;o=[]
    for r,m in realroots(p):
        if r<lo or r>hi: continue
        o.append((r,m))
    return o
if __name__=="__main__":
    # degree bound for rigour of the interpolation
    D=fmpq_poly([1])
    keys=[k for k in G if k!='S']
    for k in keys: D=D*G[k][1]//D.gcd(G[k][1])
    dN=max((G[k][0]*(D//G[k][1])).degree() for k in keys)
    print('common denominator degree',D.degree(),'max numerator degree',dN)
    for lam in ('-4','-89/20','-4452/1000','-44528/10000','-44529/10000'):
        l=fq(lam);p=at(l)
        for n,iv in I.items():
            print(lam,n,'roots in closed interval:',[(r.str(12),m) for r,m in roots_in(p,iv)])
    for m0 in (fmpq(4),fmpq(50)):
        q=fmpq_poly([c(m0) for c in P]);r=sorted(realroots(q),key=lambda t:float(t[0]))
        print('m0',m0,[(x[0].str(12),x[1]) for x in r])
    # endpoints exact factorisation
    for m0 in (fmpq(2),fmpq(68)): print(m0,fmpq_poly([c(m0) for c in P]).factor()[1])
    # full rational-coefficient leading etc
    print('P(-4;m)=',at(fmpq(-4)).factor())
