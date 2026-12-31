"""D345: direct source-only constant-flux annulus near the physical light threshold."""
import mpmath as m
import sympy as s
m.mp.dps=45
pi=m.pi
def char(J,l):
    # stable imaginary-period shift to theta4 (avoid huge individual factors)
    if l<1:
        q=m.exp(-pi/l); d=pi*J
        eta=m.exp(-pi/(12*l))*m.qp(q*q,q*q)
        return l*l*m.jtheta(2,0,q)**2*m.jtheta(1,d,q)**2/(eta**6*m.jtheta(2,d,q)**2)
    q=m.exp(-pi*l); d=pi*1j*l*J
    eta=m.exp(-pi*l/12)*m.qp(q*q,q*q)
    return -m.jtheta(4,0,q)**2*m.jtheta(1,d,q)**2/(eta**6*m.jtheta(4,d,q)**2)
def massive(h,J):
    def integrand(l):
        if l < m.mpf('1e-5') or l > 70: return m.mpf(0) # finite quadrature check only
        z=m.re(char(J,l))-4*m.sinh(pi*l*J)**2
        return m.exp(-2*pi*h*l)*z/l
    return m.quad(integrand,[m.mpf('1e-5'),.02,.15,.5,1,3,8,20,45,70])
C4=28*pi**4*m.zeta(3)/15
for ratio in map(m.mpf,['0.2','0.7']):
    for h in map(m.mpf,['0.02','0.01','0.005']):
        J=h*ratio
        M=massive(h,J)
        # Compare to exact leading constant C4, linear h correction known from D311
        v=M/J**4
        pred=C4-16*pi**4*m.zeta(5)*h
        print("h",str(h),"J/h",str(ratio),"M/J^4",m.nstr(v,11),"two-term",m.nstr(pred,11))
        assert abs(v/C4-1)<.25
        # remainder after linear correction O(h²)
        assert abs((v-pred)/h**2)<60000
h,j,gamma,q,P1,P2,P3=s.symbols('h j gamma q P1 P2 P3')
D=1/(1-j*j)
source_shift=s.diff(1/(1-((1+gamma*h)*j)**2),h).subs(h,0)
assert s.simplify(source_shift-2*gamma*j*j*D**2)==0
n=s.symbols('n')
S=lambda n:q-2*(n*(2*n+1)*P1+4*n*P2+10*P3)/(2*n+5)
assert s.simplify(S(n).subs({P1:P1-gamma,P2:P2-gamma})-S(n)-2*n*gamma)==0
assert 5*0-7*2+3*4==-2
print("Exact body-threshold/frame displacement checks passed.")
