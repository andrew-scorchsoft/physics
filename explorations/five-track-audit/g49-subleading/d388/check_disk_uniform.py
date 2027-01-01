"""D388 ordinary two-soft disk topology, circular Möbius common cuts,
regular-gauge D3 lower numerator. Not full physical UV disk."""
from itertools import combinations,combinations_with_replacement,product
import mpmath as m
import sympy as S
m.mp.dps=55
for c in (1,2):
    maxmix=0
    for V in range(1,2*c+1):
        for es in combinations(list(combinations(range(V),2)),V-1):
            seen={0}
            while True:
                ne=seen|{b for a,b in es if a in seen}|{a for a,b in es if b in seen}
                if ne==seen:break
                seen=ne
            if len(seen)!=V:continue
            inc=[[int(a==i)+int(b==i) for a,b in es] for i in range(V)]
            dg=list(map(sum,inc))
            assert not any(any(r) and all(sum(a*b for a,b in zip(r,row))%2==0 for row in inc)
                           for r in product((0,1),repeat=V-1))
            for ext in combinations_with_replacement(range(V),2):
                for marks in combinations_with_replacement(range(V),c):
                    if any(dg[i]+ext.count(i)+2*marks.count(i)<3 for i in range(V)):continue
                    for r in product((0,1),repeat=V-1):
                        if any((sum(a*b for a,b in zip(r,row))+ext.count(i))%2 for i,row in enumerate(inc)):continue
                        maxmix=max(maxmix,sum(r))
    assert maxmix==c-1
    print('disk scalar marks',c,'max mixed bridge',maxmix)
# Exact relative anisotropic shape finite shift. Integrable isolated log
# near cos(alpha)=0. Symmetry gives four times first quadrant.
I=4*m.quad(lambda a:m.cos(2*a)*m.log(m.cos(a)),[0,m.pi/4,m.pi/2])
assert abs(I-m.pi)<m.mpf('1e-45')
# Laurent coefficients of sqrt((1−q)(1−eta q)), independent power
# series recursion. Exact flux expression for image unfolding.
def coeff(eta,n=18):
    g=[m.mpc(1),-(1+eta)/2]
    for k in range(2,n+1):
        g.append(((eta if k==2 else 0)-m.fsum(g[j]*g[k-j] for j in range(1,k)))/2)
    return g
for theta0 in ('.4','1.4','1e-4','1e-10'):
    theta=m.mpf(theta0);z=m.exp(1j*theta);d=z-m.conj(z);eta=m.conj(z)/z
    g=coeff(eta)
    assert abs(g[2]+(1-eta)**2/8)<m.mpf('1e-50')
    # Mirror inversion and analytic local chart exact.
    w=m.mpc('.3','.11')
    q=lambda w:(w-z)/(w-m.conj(z))
    assert abs(q(m.conj(w))-1/m.conj(q(w)))<m.mpf('1e-48')
    assert abs((z-m.conj(z)*q(w))/(1-q(w))-w)<m.mpf('1e-43')
    # Avoid cancellation of the leading 1/rho^2 term numerically by
    # computing exact DD/ND difference after common subtraction.
    for rho0 in ('.1','.03','.003'):
        rho=m.mpf(rho0)
        diff=m.pi/abs(d)**2*((1-abs(g[1])**2)*rho**2
                 -m.fsum((k-1)*abs(g[k])**2*rho**(2*k-2)+k*abs(g[k])**2*rho**(2*k)
                         for k in range(2,len(g))))
        pred=m.pi*rho**2/4*(1-m.sin(theta)**2/4)
        assert abs(diff-pred) <= 2*rho**4*m.sin(theta)**2+m.mpf('1e-35')
        # direct circular boundary flux of g (numeric from derivative),
        # compare a nonsingular angle to avoid large cancellation at theta tiny.
        if theta>.1:
            def f(q):return -m.sqrt((1-q)*(1-eta*q))/(d*q)
            # use convergent local analytic branch at q=0 and q=infinity
            def f_inv(t):return -m.sqrt((t-1)*(t-eta))/d
            flux_inner=-m.pi*rho*m.quad(lambda a:m.diff(lambda x:abs(f(x*m.exp(1j*a)))**2,rho),[0,m.pi,2*m.pi])/(4*m.pi)
            flux_outer=-m.pi*rho*m.quad(lambda a:m.diff(lambda x:abs(f_inv(x*m.exp(1j*a)))**2,rho),[0,m.pi,2*m.pi])/(4*m.pi)
            fp=flux_inner+flux_outer
            DD=m.pi/abs(d)**2*(rho**-2-rho**2)
            assert abs(fp-DD-diff)<m.mpf('1e-24')
# For correlated b=lambda rho^2 exact product cutoff false finite remainder
rho,lam=S.symbols('rho lam',positive=True)
ID=S.pi/2*S.cot(lam*rho**2)*(rho**-2-rho**2)
assert S.simplify(S.limit(ID-S.pi/(2*lam*rho**4),rho,0)+S.pi/(2*lam)+S.pi*lam/6)==0
# D3 gauge algebra abstract contractions. t=p_parallel dot ell_parallel.
v,t,l,a,al=S.symbols('v t l a al')
tr=-4*t/S.sqrt(8);pe=-(v*l+a*t)/S.sqrt(8)
assert S.simplify(al/2*(a*tr-4*pe)-2*al*v*l/S.sqrt(8))==0
# Verify with actual 10-dimensional complex null p and reference ell.
p=S.Matrix([1,S.I,0,0,1,S.I,0,0,0,0])
# choose generic null p with p_parallel² nonzero for nontrivial quotient
p=S.Matrix([1,0,0,0,S.I,0,0,0,0,0])
n=S.Matrix([0,1,0,0,1,S.I*S.sqrt(2),0,0,0,0])
assert (p.T*p)[0]==0 and S.simplify((n.T*n)[0])==0
ell=n/(p.T*n)[0]
e=(S.eye(10)-p*ell.T-ell*p.T)/S.sqrt(8)
D=S.diag(*([1]*4+[-1]*6));pp=(p+D*p)/2
for i in range(4,10):
    V=al/2*(p[i]*S.trace(e*D)-4*(pp.T*e)[i])
    assert S.simplify(V-2*al*(pp.T*pp)[0]*ell[i]/S.sqrt(8))==0
s,L=S.symbols('s L',positive=True)
C=(1-S.exp(-L*s))/s
for j in range(3):
    assert S.simplify(S.limit(S.diff(C,s,j),s,0)-(-1)**j*L**(j+1)/(j+1))==0
assert S.simplify(s*C+S.exp(-L*s)-1)==0
print('D388 common holomorphic cut, anisotropic shift, gauge numerator and strip PASS')
# RR-DISK nonlinear correlated chart parity. Exact real K before measure;
# use signed extension around either boundary with angles unwrapped.
q=m.mpc('.19','.23')
def unwrap(arg,end):
    if end==m.pi and arg<0:return arg+2*m.pi
    return arg
def rK(theta,psi,t):
    dm=m.cosh(t)-m.cos(theta-psi);dp=m.cosh(t)-m.cos(theta+psi)
    kd=-2*m.tan(theta/2)*m.tan(psi/2)*(m.cosh(t)+1+m.cos(theta)+m.cos(psi))/(dm*dp)
    kn=-2*m.cosh(t/2)*(m.cosh(t)+1-2*m.sin(theta/2)**2*m.sin(psi/2)**2)/(m.cos(theta/2)*m.cos(psi/2)*dm*dp)
    return kd,kn
for end in (m.mpf(0),m.pi):
    dlt=m.mpf('.03')
    for sign in (1,-1):
        delta=sign*dlt
        theta=end+delta
        z=m.exp(1j*theta);w=(z-m.conj(z)*q)/(1-q)
        psi=unwrap(m.arg(w),end);t=m.log(abs(w))
        theta2=end-delta;z2=m.exp(1j*theta2);w2=(z2-m.conj(z2)*m.conj(q))/(1-m.conj(q))
        psi2=unwrap(m.arg(w2),end);t2=m.log(abs(w2))
        for x,y in zip(rK(theta,psi,t),rK(theta2,psi2,t2)):
            assert abs(x-y)<m.mpf('1e-40')*max(1,abs(x))
print('D388 RR nonlinear Möbius parity review PASS')
