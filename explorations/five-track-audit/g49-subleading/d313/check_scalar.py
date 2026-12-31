"""Mixed NSNS two-twist angular cell. No RR or BV constant assigned."""
import mpmath as m
import sympy as s
q = s.symbols('Q')
a = -(1+q)/2
b = -s.Rational(1,2)
trace = ((1+q)*(a+b)/a+(3+2*q)-3*q*(a+1)/(a+b+1))/2
assert s.cancel(trace-4) == 0
m.mp.dps = 55
def H(Q):
    return m.gamma((1-Q)/2)/(m.sqrt(m.pi)*m.gamma(1-Q/2))
def answer(Q):
    return 4*m.pi*Q*H(Q)
def cell(Q, shift=0):
    # Integrate in angular distance t from DD. Subtract a total derivative
    # near DD, then move the angular cutoff by shift * delta^2.
    d = m.mpf('1e-15')
    h = d+shift*d*d
    def integrand(t):
        c = m.cos(t)
        return (5+3*c)*(1+Q*(1-c)/2)*m.cos(t/2)**(-Q)/m.sin(t)**2
    # At N, the variable x=pi-t avoids a roundoff zero.
    tail = lambda x: ((5-3*m.cos(x))*(1+Q*(1+m.cos(x))/2)
                      *m.sin(x/2)**(-Q)/m.sin(x)**2)
    return (m.quad(lambda t: integrand(t)-8/t**2,[h,1])
            + m.quad(tail,[0,m.pi-1])-8+8*(1/h-1/d))
for Q in map(m.mpf, ('-1.7','-2.25','-4','-8.1')):
    for c in (0,1,-2):
        assert abs(cell(Q,c)+8*c-answer(Q)) < m.mpf('1e-11')
assert m.almosteq(m.diff(answer,0),4*m.pi)
assert m.almosteq(m.diff(H,0),m.log(2))
# Slope relative to the displacement second derivative, then to the
# one-point function. Constants in the mixed trace would require matching.
x,k,g = s.symbols('alphaPrime k g', positive=True)
slope = (x/8*4*s.pi)/(-2*s.pi*x**2*k**2)*(-s.pi**2*x*k**2/2)*g/s.pi**3
assert s.simplify(slope-g/(8*s.pi)) == 0
assert s.simplify(slope/s.sqrt(g/(16*s.pi**3))-s.sqrt(s.pi*g)/2) == 0
print('NSNS trace, 12 finite-part checks, H(0), slope and displacement ratio pass')
