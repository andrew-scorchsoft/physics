"""Independent finite checks for D295, not a worldsheet amplitude calculation."""
import itertools as it
import mpmath as m
import sympy as s
m.mp.dps=65

def sig(n,p):
    return sum(m.mpf(d)**p for d in range(1,n+1) if n%d==0)

def e4_delta(tau):
    q=m.exp(2j*m.pi*tau)
    E4=1+240*sum(sig(n,3)*q**n for n in range(1,45))
    Delta=q*m.fprod((1-q**n)**24 for n in range(1,45))
    return E4,Delta

def lattice(tau,s0,L=12):
    x,y=tau.real,tau.imag
    out=m.mpf('0')
    for a,b in it.product(range(-L,L+1),repeat=2):
        if a==b==0:continue
        out+=(y/((a+b*x)**2+(b*y)**2))**s0
    return out/(2*m.zeta(2*s0))

def H(tau,r,den):
    y=tau.imag; E4,D=e4_delta(tau)
    return y**12*(D*m.conj(E4**3)+m.conj(D)*E4**3).real/den

# Numerical S and T invariance, independently via lattice sum.
for rr in (m.mpf('0.5'),m.mpf('1')):
    tau=m.mpc('0.21','1.12')
    hv=H(tau,rr,lattice(tau,12+rr))
    for t in (-1/tau,tau+1):
        ht=H(t,rr,lattice(t,12+rr))
        assert abs(ht/hv-1)<m.mpf('1e-19')
    print('S/T numerical check passed r=',rr)

# Finite Fourier coefficients from Poisson-summed E. Reuse y-dependent Bessel weights.
for rr in (m.mpf('0.5'),m.mpf('1')):
    ss=12+rr
    for y in (m.mpf(2),m.mpf(3)):
        phi=m.sqrt(m.pi)*m.gamma(ss-m.mpf('0.5'))*m.zeta(2*ss-1)/(m.gamma(ss)*m.zeta(2*ss))
        ws=[4*m.pi**ss/(m.gamma(ss)*m.zeta(2*ss))*m.sqrt(y)*m.mpf(n)**(ss-m.mpf('0.5'))*sig(n,1-2*ss)*m.besselk(ss-m.mpf('0.5'),2*m.pi*n*y) for n in range(1,20)]
        M=96; vals=[]
        for j in range(M):
            x=m.mpf(j)/M
            den=y**ss+phi*y**(1-ss)+sum(w*m.cos(2*m.pi*n*x) for n,w in enumerate(ws,1))
            vals.append(H(m.mpc(x,y),rr,den))
        out=[]
        for k,target in [(1,1),(2,-24),(3,252)]:
            c=sum(vals[j]*m.cos(2*m.pi*k*j/M) for j in range(M))/M
            norm=y**rr*m.exp(2*m.pi*k*y)*c
            out.append(m.nstr(norm,10))
            if y==3: assert abs(norm-target)<m.mpf('0.2')
        c0=sum(vals)/M
        print('r=',rr,'y=',y,'scaled charged coefficients',out,'neutral mode',m.nstr(c0,6))

# Exact one-instanton radial algebra.
a=s.symbols('a',positive=True)
b=s.symbols('b')
I=lambda p:s.gamma(s.Rational(p+1,2))/(2*a**s.Rational(p+1,2))
assert s.simplify(I(7)/I(6)-16/(5*s.sqrt(s.pi*a)))==0
assert s.simplify(a*I(9)-4*I(7))==0
assert s.simplify(8*b*I(7)-2*b*a*I(9))==0
assert s.simplify(I(5)/I(6)-s.Rational(16,15)*s.sqrt(a/s.pi))==0
print('Radial moments and first-order change-of-coordinate cancellation: exact')
# Gaussian hypermultiplet metric cancellation under the stated two-derivative hypotheses.
V=s.symbols('V',positive=True)
assert s.simplify(V*V**3*V**(-4))==1
J=s.symbols('J1 J2 J3',real=True)
Z=(s.pi/a)**s.Rational(3,2)*s.exp(sum(x*x for x in J)/(4*a))
at0={x:0 for x in J}
assert s.simplify(s.diff(Z,J[0],2,J[1],2).subs(at0)-Z.subs(at0)/(4*a*a))==0
assert s.simplify(s.diff(Z*s.exp(-sum(x*x for x in J)/(4*a)),J[0],4))==0
print('Gibbons-Hawking weight cancellation and linear versus shifted FI Gaussian: exact')

# Colour-orientation-sensitive one-photon determinant trace.
import numpy as np
J2=np.array([[0,1],[-1,0]],complex)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
rng=np.random.default_rng(295)
for _ in range(25):
    w=rng.normal(size=2)+1j*rng.normal(size=2); F=rng.normal(size=3)
    r=np.vdot(w,w).real; W=np.einsum('i,aij,j->a',w.conj(),pauli,w)
    FF=np.einsum('a,aij->ij',F,pauli); U=np.column_stack((w,J2@w.conj()))
    c1,c2=rng.normal(size=2)
    delta=np.column_stack((c1*FF@w,c2*FF@J2@w.conj()))
    assert np.allclose(U.conj().T@U,r*np.eye(2))
    assert np.allclose(np.trace(np.linalg.solve(U,delta)),(c1-c2)*np.dot(F,W)/r)
print('Orientation-sensitive determinant trace: 25 finite checks passed')

# Explicit eight-Grassmann local D-term supervertex certificate.
def mul(x,y):
    out={}
    for a,c in x.items():
        for b,d in y.items():
            if a&b:continue
            swaps=sum((b&((1<<i)-1)).bit_count() for i in range(8) if a&(1<<i))
            out[a|b]=out.get(a|b,0)+c*d*(-1)**swaps
    return out
def B(side1,side2):
    out={}
    for p in it.permutations(range(4)):
        parity=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        m0={0:parity}
        for side,q in zip((side1,side1,side2,side2),p):m0=mul(m0,{1<<(4*side+q):1})
        for k,v in m0.items():out[k]=out.get(k,0)+v
    return out
# tilde lambda_1=tilde lambda_3=(1,0), tilde lambda_2=tilde lambda_4=(0,1)
coeffs=[mul(B(0,1),B(0,1)).get(255,0),mul(B(0,0),B(1,1)).get(255,0),mul(B(0,1),B(1,0)).get(255,0)]
assert coeffs==[96,576,96],coeffs
print('Local D-term exterior-algebra certificate:',coeffs,'sum',sum(coeffs))
# Algebraic example: zero-mode saturation alone does not kill an invariant
# four-Ramond insertion. Use four flavours, diagonal mixing sqrt(r).
r=s.symbols('r',positive=True)
def contract(x,y):
    typ1,A=x;typ2,B=y
    if A!=B:return 0
    if (typ1,typ2) in [('L1','M'),('L2','Mb')]:return 1/s.sqrt(r)
    if (typ2,typ1) in [('L1','M'),('L2','Mb')]:return -1/s.sqrt(r)
    return 0
def wick4(a,b,c,d):
    return contract(a,b)*contract(c,d)-contract(a,c)*contract(b,d)+contract(a,d)*contract(b,c)
value=0
for A,B in it.product(range(4),repeat=2):
    value+=wick4(('L1',A),('L2',B),('M',A),('Mb',B))
    value-=wick4(('L2',A),('L1',B),('M',A),('Mb',B))
assert s.simplify(value)==-20/r
print('Toy invariant four-Ramond Gaussian contraction:',value,'not a physical SFT coefficient')
