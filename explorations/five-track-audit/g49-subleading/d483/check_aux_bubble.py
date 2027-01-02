"""Exact B.1 neutral and central ordinary chart; not physical mass."""
import sympy as S
import mpmath as m
s,a,v=S.symbols('s a v',positive=True)
f1=lambda w:2*w/(2*a+w)
f2=lambda w:(2*a+w)/(2*a-w)
f3=lambda w:(w-2*a)/(2*w)
zm=(1-s)/2;zp=(1+s)/2
t=(s+1)/(s-1);yn=t*t;ym=(s+1)**2/(4*s)
N=lambda x:zp/zm*(x-zm)/(x-zp)
F=lambda x:(1+s*(x-1)/(x+1))/2
M=lambda x:(zm-1)*x/(zm-x)
P=lambda x:S.Rational(1,2)+s/(2*(1-2*x))
assert S.simplify(N(F(v))-t*v)==0
assert S.simplify(N(0)-1)==0 and S.simplify(N(1)-yn)==0
assert S.simplify(M(0))==0 and S.simplify(M(1)-1)==0
auxrad=t/a
mapsN=[N(F(f1(v))),-1/N(F(f3(v))),N(f1(v)),N(f2(v))]
mapsM=[M(f1(v)),-1/M(P(f2(v))),M(f2(v)),M(P(f1(v)))]
expectN=[(auxrad,-1/(2*a)),(auxrad/yn,1/(2*a)),
         ((yn-1)/(t*a),-(s-3)/(2*a*(s+1))),((yn-1)*auxrad,(s+3)/(2*a*(s-1)))]
expectM=[(auxrad,-(s+3)/(2*a*(s-1))),(auxrad/ym,(s+3)/(2*a*(s-1))),
         (1/(t*a),(s-3)/(2*a*(s+1))),((ym-1)*auxrad,1/(2*a))]
for maps,expect in [(mapsN,expectN),(mapsM,expectM)]:
    for f,(A,B) in zip(maps,expect):
        f=S.factor(f)
        d=S.factor(S.diff(f,v).subs(v,0));b=S.factor(S.diff(f,v,2).subs(v,0)/(2*d))
        assert S.simplify(d-A)==0 and S.simplify(b-B)==0
# Neutral chart orientation and p averaging.
V=lambda y,p:S.factor(1+(y/p-p*p)/(p-y))
pvals=[-1,S.Rational(1,2),2]
avg=S.factor(sum(V(yn,t*p0) for p0 in pvals)/3)
assert S.factor(avg+(s*s+21)/(s*s-9))==0
assert S.factor(s*S.diff(2*S.log(t),s)+4*s/(s*s-1))==0
assert S.factor(s*S.diff(S.log(a/t),s)-2*s/(s*s-1))==0
Nv=S.Rational(5,2)*S.log((s+3)/(s-3))-S.Rational(11,2)*S.log((s+1)/(s-1))
assert S.factor(S.diff(Nv,s)-4*avg/(s*s-1))==0
# Central ratio of hyperbolic factors (positive real branch).
shN=2*s/(s*s-1);shM=(s-1)**2/(4*S.sqrt(s)*(s+1))
assert S.simplify(shM/shN-(s-1)**3/(8*s**S.Rational(3,2)))==0
# Mixed D403 prior, sign-calibrated retained term.
m.mp.dps=45
for alpha in (3,5,8,20):
    s0=m.mpf(4*alpha**2)
    y0=((s0+1)/(s0-1))**2;y1=(s0+1)**2/(4*s0)
    A=(s0+1)/(alpha*(s0-1));A1=(s0-1)/(alpha*(s0+1))
    for j in range(101):
        u=m.mpf(j)/100
        y=y0+(y1-y0)*u
        B0=-(1-u)/(2*alpha)-u*(s0+3)/(2*alpha*(s0-1))
        B1=(2*u-1)*(s0-3)/(2*alpha*(s0+1));B2=-B0
        w1=A1*min(1,y-1);w2=A*(y-1)
        assert A/(1-B0)<1-w1/(1+B1)
        assert 1+w1/(1-B1)<y-w2/(1+B2)
        assert y+w2/(1-B2)<y*(1+B2)/A
        assert -y*(1-B2)/A<-A/(1+B0)
    N16=m.mpf('2.5')*m.log((s0+3)/(s0-3))-m.mpf('5.5')*m.log((s0+1)/(s0-1))
    # independent L-space with exact rational density
    fn=lambda ss:4*(ss**2+21)/((ss**2-9)*(ss**2-1))
    Nquad=m.quad(fn,[s0,2*s0,4*s0,m.inf])
    assert abs(Nquad-N16)<m.mpf('1e-38')
    tN=m.log(y0);tM=m.log(y1)
    C16=2*m.log((s0-1)**3/(8*s0**m.mpf('1.5')))
    assert abs(m.quad(lambda x:m.coth(x/2),[tN,(tN+tM)/2,tM])-C16)<m.mpf('1e-38')
    M16=16*s0/(s0*s0-1)+2*m.log1p(-1/s0)
    fm=lambda ss:(14*ss**3-2*ss**2+18*ss+2)/(ss*(ss**2-1)**2)
    assert abs(m.quad(fm,[s0,2*s0,4*s0,m.inf])-M16)<m.mpf('1e-38')
    vtot=(N16+C16+M16)/16
    print(alpha,'neutral/central/mixed/total',*(m.nstr(x,18) for x in [N16/16,C16/16,M16/16,vtot]))
print('PASS exact neutral sewn maps, central germ safety, cyclic mean and all three ordinary tree integrals')
