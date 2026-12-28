# Metric data in the gauge of 1908.01800 (alpha=0, gamma=-beta sqrt((l-1)(l+2))): Q versus K, generic radial function.
# Expect -4GQ = -(la/8) int N f^2 (mode I, h=f T1m) and -(1/8) int N [phi'^2+L phi^2/r^2] (mode II, phi=gamma r h_te), no edge terms.
# usage: blind-modes.py l [l ...]
import sys, importlib; sys.dont_write_bytecode=True
globals().update({k:v for k,v in vars(importlib.import_module('blind-metric')).items() if not k.startswith('__')})
R=sp.symbols('R',positive=True)
def Qdens(l,comps):
    """returns (bulk integrand of -4G Q before by-parts, boundary A2)"""
    c1,F2,V2,A2=quad(l,comps)
    N=(R**2-r**2)/(2*R)
    return c1,sp.expand(sp.Rational(1,2)*N*F2*r**2-(2/R)*V2*r**2),A2*r**2
def reduce_quadratic(D,u):
    """integrate by parts int_0^R D dr for D quadratic in u,u',u''..; -> a u''^2? etc. returns (dict bulk, boundary at R expression)"""
    D=sp.expand(D); bd=0
    u0=u; d=lambda n: sp.diff(u,r,n) if n else u
    changed=True
    while changed:
        changed=False
        for n in range(6,-1,-1):
            for m in range(n-1,-1,-1):
                t=sp.expand(D).coeff(d(n)) if n>0 else 0
                if t==0: continue
                c=sp.expand(t).coeff(d(m)) if m>0 else sp.expand(t).subs(d(0),sp.Symbol('U')).coeff(sp.Symbol('U')) if not t.has(sp.Derivative) else sum(q for q in [sp.expand(t).as_independent(*[d(k) for k in range(1,8)],as_Add=True)[0].coeff(d(0))])
                c=sp.simplify(c)
                if c==0: continue
                D=sp.expand(D-c*d(n)*d(m))
                if n==m+1:
                    bd+=c*d(m)**2/2; D=sp.expand(D-sp.diff(c,r)*d(m)**2/2)
                else:
                    bd+=c*d(n-1)*d(m); D=sp.expand(D-sp.diff(c,r)*d(n-1)*d(m)-c*d(n-1)*d(m+1))
                changed=True; break
            if changed: break
    return D,sp.simplify(bd)
if __name__=='__main__':
    f=sp.Function('f')(r); ph=sp.Function('p')(r); N=(R**2-r**2)/(2*R)
    for l in map(int,sys.argv[1:] or ['2']):
        L=l*(l+1); la=(l-1)*(l+2)
        c1,D,A2=Qdens(l,dict(m1=f)); B,bd=reduce_quadratic(D,f)
        print(l,'I : constraint',c1,' residual',sp.simplify(B+N*la*f**2/8),' edge',sp.simplify((bd+A2).subs(r,R)),flush=True)
        g=-sp.sqrt(la); ff=ph/(g*r)
        c1,D,A2=Qdens(l,dict(e1=ff,e2=g*ff,l0=sp.sqrt(sp.Rational(L,2))*ff)); B,bd=reduce_quadratic(D,ph)
        print(l,'II: constraint',c1,' residual',sp.simplify(B+N*(sp.diff(ph,r)**2+L*ph**2/r**2)/8),' edge',sp.simplify((bd+A2).subs(r,R)),flush=True)
        cp=quad(l,dict(e1=f,e2=-f/sp.sqrt(la),l0=sp.sqrt(sp.Rational(la,2))*f))[0]
        print(l,'   constraint for the printed (gabe) gamma=-beta/sqrt(la), h0l=sqrt(la/2) beta h:',cp,flush=True)
