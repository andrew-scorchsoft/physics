import itertools
import mpmath as mp
import sympy as s
u,v=s.symbols('u v', real=True, positive=True)
a,c,d=(1-u)/v,(u*u+v*v-u)/v,u/v
q=s.expand(a*a+c*c+d*d)
assert s.simplify(v*v*(s.diff(q,u,2)+s.diff(q,v,2))-6*q-6)==0
assert s.simplify(-v*s.diff(q,u).subs(u,0)-2*(v+1/v))==0
assert s.simplify(a*c+a*d+c*d)==1
assert s.simplify(a*(c+d)+c*(a+d)+d*(a+c))==2
mp.mp.dps=40
for t in [mp.mpf('.5'),mp.mpf('1.2'),mp.mpf('2')]:
    minimum=[]
    for n1,n2,w1,w2 in itertools.product(range(-3,4),repeat=4):
        if n1*w1+n2*w2!=1: continue
        A=t*n2*n2+w1*w1/t; B=t*n1*n1+w2*w2/t
        if abs(A*B-1)<mp.mpf('1e-30'):
            minimum.append((n1,n2,w1,w2))
        else:
            assert A*B>1+min(t*t,t**-2)-mp.mpf('1e-30')
    assert len(minimum)==4
    y=mp.mpf('30'); x=2*mp.pi*y
    # v=(sqrt(B/A))*exp(z) removes dangerous exponential for quadrature.
    total=0
    for n1,n2,w1,w2 in minimum:
        A=t*n2*n2+w1*w1/t; B=t*n1*n1+w2*w2/t
        scale=mp.sqrt(B/A)
        def integrand(z):
            v=scale*mp.exp(z)
            return (v+1/v)*mp.exp(-mp.pi*y*(A*v+B/v-2))
        total+=y/t*mp.quad(integrand,[-4,-1,0,1,4])
    exact=8*y*(1+t**-2)*mp.exp(x)*mp.besselk(1,x)
    assert abs(total/exact-1)<mp.mpf('1e-22')
    asymp=4*(1+t**-2)*mp.sqrt(y)
    assert abs(total/asymp-1)<mp.mpf('.003')
    print('t',mp.nstr(t), 'four-axis scaled B',mp.nstr(total,12),'exact',mp.nstr(exact,12))
print('PASS shape Laplacian, normal sign, permutation and Bessel boundary')
