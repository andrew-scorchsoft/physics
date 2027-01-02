"""Exact theta/contour and retained Gaussian diagnostic (not physical mass)."""
import mpmath as m
import sympy as S
m.mp.dps=45
signs={2:-1,3:1,4:-1}
for t,y in [(m.mpf('.8'),m.mpf('.17')),(m.mpf('1.3'),m.mpf('.39')),(m.mpf('2'),m.mpf('.7'))]:
    ta=1j*t; z=1j*y; u=z/2; q=m.exp(-m.pi*t)
    th=lambda n,s:m.jtheta(n,m.pi*s,q)
    L=lambda n,s:m.pi*m.jtheta(n,m.pi*s,q,1)/th(n,s)
    E=lambda s:th(1,s)/(m.pi*m.jtheta(1,0,q,1))
    A={n:signs[n]*th(n,0)**2*th(n,u)**2 for n in signs}
    spin=lambda s:sum(A[n]*th(n,s)/th(n,s-z) for n in signs)
    assert abs(spin(u))<m.mpf('1e-40')
    assert abs(spin(u+ta/2)-2*m.exp(-m.pi*1j*z)*th(4,0)**2*th(4,u)**2)<m.mpf('1e-40')
    F=lambda n,s:E(s-z)/E(s)/E(z)*th(n,s)/th(n,s-z)
    means=[]
    for s0,pure in [(u,False),((z+ta)/2,True)]:
        val=0
        for n in signs:
            r=th(n,0)/th(n,z)
            c=-1/E(z)+r*(L(n,u)+L(1,u)-1j*m.pi*int(n!=2))
            actual=m.quad(lambda x:F(n,x+s0),[0,.25,.5,.75,1])
            target=c+2j*m.pi*r*int(not pure or n!=2)
            assert abs(actual-target)<m.mpf('1e-35')
            val+=A[n]*actual
        means.append(val)
    r=2*m.pi*1j*th(2,0)**3*th(2,u)**2/th(2,z)
    assert abs(means[1]-means[0]-r)<m.mpf('1e-35')
    print('contours',t,y,*(m.nstr(v,19) for v in means),'delta',m.nstr(r,19))
    D=lambda p:sum(signs[n]*th(n,0)**4*L(n,p) for n in signs)
    Pi=lambda p:sum(signs[n]*th(n,0)**6/th(n,p)**2 for n in signs)
    for p in (m.mpc('.11','.07'),m.mpc('.3','.13'),m.mpc('0','.23')):
        assert abs(m.diff(lambda v:L(1,v),p,2)*E(p)**2*Pi(p)+2*D(p))<m.mpf('1e-38')
    assert abs(sum(signs[n]*th(n,0)**4 for n in signs))<m.mpf('1e-40')
    assert abs(sum(signs[n]*th(n,0)**3*m.pi**2*m.jtheta(n,0,q,2) for n in signs))<m.mpf('1e-40')
    # Half-period residues of the auxiliary identity, from theta constants.
    e12=m.pi**2*th(4,0)**4; e13=m.pi**2*th(3,0)**4; e23=m.pi**2*th(2,0)**4
    wp2={2:2*e12*e13,3:-2*e12*e23,4:2*e13*e23}
    phase={2:1,3:-1,4:1}
    derivative=m.pi*m.jtheta(1,0,q,1)
    for n in signs:
        res=-wp2[n]*phase[n]*signs[n]*th(n,0)**8/derivative**4
        assert abs(res+2*signs[n]*th(n,0)**4)<m.mpf('1e-38')
# Two complex W modes. Canonical real basis w=(x+iy)/sqrt2.
a=S.symbols('a:4',real=True); C,h,LL,TT=S.symbols('C h L T',positive=True)
u=sum(x*x for x in a)/2; S4=u**2/(16*C)
lap=sum(S.diff(S4,x,2) for x in a)
assert S.simplify(lap/2-3*u/(8*C))==0
Dlt=(S.exp(-LL*h)-S.exp(-TT*h))/h
assert S.simplify(S.limit(Dlt,h,0)-(TT-LL))==0
# Equivalent complex Gaussian trace.
w=S.symbols('w0:2'); b=S.symbols('b0:2'); u2=sum(wi*bi for wi,bi in zip(w,b))
assert S.simplify(sum(S.diff(u2**2,w[i],b[i]) for i in range(2))-6*u2)==0
print('separating elliptic residues and exact retained Gaussian contraction passed')
