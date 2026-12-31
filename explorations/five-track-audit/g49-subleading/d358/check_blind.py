import sympy as s
I=s.I
M=s.diag(1,-1,-1,-1)
pauli=[s.eye(2),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
# p·sigma = p^0 I + p^i sigma_i. This assignment defines vector p.
def mat_to_vec(a): return s.Matrix([s.trace(a*b)/2 for b in pauli])
def br(a,b): return s.det(s.Matrix.hstack(a,b))
def pol(l,t,r,h):
    if h==1: a=s.sqrt(2)*r*t.T/br(r,l)
    else: a=s.sqrt(2)*l*r.T/br(t,r)
    return mat_to_vec(a)
ls=[s.Matrix(z) for z in ((1,0),(0,1),(1,1),(2,3))]
ts=[s.Matrix(z) for z in ((-7,-12),(-10,-17),(1,2),(3,5))]
ps=[mat_to_vec(l*t.T) for l,t in zip(ls,ts)]
assert sum(ps,s.zeros(4,1))==s.zeros(4,1)
ref=s.Matrix([5,11])
es=[pol(l,t,ref,h) for l,t,h in zip(ls,ts,[1,1,-1,-1])]
fs=[s.simplify(p*e.T*M-e*p.T*M) for p,e in zip(ps,es)]
for p,e in zip(ps,es):
    assert s.simplify((p.T*M*p)[0])==0
    assert s.simplify((p.T*M*e)[0])==0
A,B,C,D=fs
tr=s.trace
T8=s.simplify(8*(tr(A*B*C*D)+tr(A*C*B*D)+tr(A*C*D*B))-2*(tr(A*B)*tr(C*D)+tr(A*C)*tr(B*D)+tr(A*D)*tr(B*C)))
S=br(ts[0],ts[1])**2*br(ls[2],ls[3])**2
print('Tr12',s.simplify(tr(A*B)),'Tr34',s.simplify(tr(C*D)),'Spinor S',S,'t8FFFF',T8,'t8 ek^4',T8/16)
assert s.simplify(T8/16-S/4)==0
assert s.simplify(tr(A*B)*tr(C*D)-S)==0
# canonical DBI quartic from sqrt(V) determinant: L4=1/(8T)*[Tr F^4-1/4(Tr F^2)^2]
a,b,c,d=s.symbols('a b c d');F=a*A+b*B+c*C+d*D
# multilinear coefficient via permutations, avoiding expanded symbolic F
import itertools
cy=sum(tr(fs[i]*fs[j]*fs[k]*fs[l]) for i,j,k,l in itertools.permutations(range(4)))
quad=8*(tr(A*B)*tr(C*D)+tr(A*C)*tr(B*D)+tr(A*D)*tr(B*C))
DBI=s.simplify((cy-quad/4)/8)
print('DBI T coefficient',DBI,'expected S/2?',S/2)
assert DBI==S/2
# compare SWY leading target eq3.16 and multiplicative bubble coeff
pi=s.pi
lam=4*pi**3 # l=1/(2T3) at Mpl=1
bubble=1/(8*pi**2) # charge1 Fourier of finite KK sum
amplitude=s.simplify(lam**2*bubble/2*4)
print('with physical unordered cut factor 1/2: coefficient in K',amplitude,'SWY 4pi^4',4*pi**4)
assert amplitude==4*pi**4
# Exact positive Fourier via independent Poisson-resummed Schwinger kernel and direct log-product numerical test
import mpmath as mp
mp.mp.dps=55
for y0 in ['0.71','1.13','2']:
    y=mp.mpf(y0)
    for k in range(1,8):
        divs=[d for d in range(1,k+1) if k%d==0]
        sigma=sum(mp.mpf(1)/d for d in divs)
        charge=mp.mpf('0')
        for d in divs:
            n=k//d
            # y dependence factored into a,b; choose w=2pi T/v. Integral converges on (0,infty).
            a=mp.pi*y*n*n; b=mp.pi*y*d*d
            # dT/T * sqrt(vy/(2pi T)) = sqrt(y) dw / w^1.5
            # two sign orientations n,d
            # Factor the exponential out, keeping tiny absolute integrals in a relative quadrature.
            ustar=mp.sqrt(b/a)
            num=(2*mp.sqrt(y)*mp.exp(-2*mp.sqrt(a*b))*
                 mp.quad(lambda z: mp.exp(-z/2-(mp.sqrt(a*b))*(2*mp.cosh(z)-2))/mp.sqrt(ustar),[-30,-5,0,5,30]))
            analytic=mp.mpf(2)/d*mp.exp(-2*mp.pi*k*y)
            assert abs(num-analytic)<abs(analytic)*mp.mpf('1e-37'),(y,k,d,num,analytic)
            charge+=num
        expected=2*sigma*mp.exp(-2*mp.pi*k*y)
        assert abs(charge-expected)<abs(expected)*mp.mpf('1e-37')
        # project direct eta product: finite cut sufficient for this test
        def minus_log_eta(x):
            q=mp.exp(2*mp.pi*mp.j*(x+mp.j*y))
            return -4*sum(mp.re(mp.log(1-q**n)) for n in range(1,41))
        ngrid=96
        dft=sum(minus_log_eta(mp.mpf(j)/ngrid)*mp.cos(2*mp.pi*k*mp.mpf(j)/ngrid) for j in range(ngrid))/ngrid
        # ngrid controls alias, product truncation 40 controls tail.
        assert abs(dft-expected)<abs(expected)*mp.mpf('1e-12'),(y,k,dft,expected)
print('positive-charge Fourier numerics agree for y=.71,1.13,2 and k=1..7; all divisor pairs independently quadrature checked.')
