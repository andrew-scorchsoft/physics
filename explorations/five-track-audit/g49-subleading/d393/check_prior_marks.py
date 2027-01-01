"""Exact checks of the published adjacent source calibrations; no D3 proof."""
import sympy as sp
s,u,t,v,a,b,h,K = sp.symbols("s u t v a b h K", real=True)
for sign in (-1,1):
    r = (1+s)**sp.Rational(sign,4)/(1+s**2/32)
    expected = 1+sign*s/4-sign*s**2/8
    assert sp.series(r-expected,s,0,3).removeO().expand()==0
    raw = (1+s)**sp.Rational(sign,4)
    sf = s # inverse u=s-s²/2
    inv = u+u**2/2
    assert sp.series(r.subs(s,inv),u,0,3).removeO().expand()==1+sign*u/4
    assert sp.series(raw.subs(s,inv),u,0,3).removeO().expand()==1+sign*u/4+u**2/32

norm = (sp.exp(t)-1)**2+(sp.exp(-t)-1)**2
r = 1/(1+norm/32)
assert sp.diff(r,t,2).subs(t,0)==-sp.Rational(1,8)
for p in (-1,1):
    for q in (-1,1):
        rr=sp.exp(t*(p*a+q*b)/4)/(1+((sp.exp(a*t)-1)**2+(sp.exp(b*t)-1)**2)/32)
        assert sp.simplify(sp.diff(rr,t,2).subs(t,0)-((p*a+q*b)**2/16-(a*a+b*b)/16))==0

A=sp.Matrix([[a,b],[b,2*a]])
B=sp.Matrix([[b,a],[a,2*b]])
X=t*A+v*B
jet=sp.trace(X.T*X)/32
assert sp.simplify(sp.diff(jet,t,v)-sp.trace(A*B)/16)==0

# Eq. (3.6) derivatives, (3.9--3.12) scaling; A=-K0 at mu=1.
mu=sp.Symbol("mu",positive=True)
disk=-K*mu**h
ann=-h*sp.log(mu)/2
f=sp.diff(disk,mu,2)/sp.diff(disk,mu)**2
g=sp.diff(ann,mu)/sp.diff(disk,mu)
assert sp.simplify(f.subs(mu,1)-(1/h-1)/K)==0
assert sp.simplify(g.subs(mu,1)-1/(2*K))==0

y,x,c,L=sp.symbols("y x c L", positive=True)
F=sp.exp(2*sp.pi*sp.I*x-2*sp.pi*y)*(1+c/sp.sqrt(y))
delta=-L*y*sp.diff(F,y)/16
scaled=sp.simplify(delta/sp.exp(2*sp.pi*sp.I*x-2*sp.pi*y))
assert sp.simplify(scaled-L*(sp.pi*y/8+sp.pi*c*sp.sqrt(y)/8+c/(32*sp.sqrt(y))))==0
print("PASS: two SFT gluing choices, constant area, four mixed signs, mixed sources, KPZ ratios, conditional IIB jet.")
