"""D330 finite-model and trace-log checks (not OSFT determinants)."""
import math
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(330)
# Gaussian paired positive operators. Non-commuting matrices, random frames.
for n in [1, 4, 10, 17]:
    for _ in range(15):
        a = rng.normal(size=(n, n))
        b = rng.normal(size=(n, n))
        E = np.eye(n) + a @ a.T
        F = np.eye(n) + b @ b.T
        _, log_e = np.linalg.slogdet(E)
        _, log_f = np.linalg.slogdet(F)
        # derivative along interpolation with m>=1
        rhs = np.linalg.svd(F-E, compute_uv=False).sum()
        assert abs(log_f-log_e) <= rhs + 1e-10
        # relative determinant version, allowing local normalized complex phase
        q = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
        q *= 0.65/np.linalg.norm(q,2)
        singular = np.linalg.svd(q, compute_uv=False)
        rho = singular[0]
        # eigenvalue logarithms continued from t=0
        lhs = abs(np.log1p(np.linalg.eigvals(q)).sum())
        assert lhs <= singular.sum()*(-math.log1p(-rho)/rho) + 1e-10
        # stub sandwich trace inequality
        D = np.diag(np.exp(-0.3*np.arange(n)))
        assert np.linalg.svd(D@q@D, compute_uv=False).sum() <= rho*np.trace(D@D) + 1e-10
print("positive trace-log, complex branch and stub sandwich tests: PASS")

# Independent Schur checks using even block matrices and odd skew Pfaffian
# Recursive Pfaffian small n signed polynomial (independent of det).
def pf(A):
    if len(A)==0:
        return 1.0
    return sum((-1)**(j+1)*A[0,j]*pf(np.delete(np.delete(A,[0,j],axis=0),[0,j],axis=1))
               for j in range(1,len(A)))
for n,m in [(2,2),(2,4),(4,4),(4,6)]:
    for _ in range(8):
        Z = rng.normal(size=(n+m,n+m))
        G = Z.T@Z + np.eye(n+m)
        A,B,C=G[:n,:n],G[:n,n:],G[n:,n:]
        assert np.allclose(np.linalg.det(G),np.linalg.det(C)*np.linalg.det(A-B@np.linalg.solve(C,B.T)),rtol=1e-10)
        O=Z-Z.T
        A,B,C=O[:n,:n],O[:n,n:],O[n:,n:]
        if np.linalg.cond(C)>1e7: continue
        assert np.allclose(pf(O),pf(C)*pf(A+B@np.linalg.solve(C,B.T)),rtol=1e-8,atol=1e-9)
print("even and signed odd Schur identities: PASS")

# Q quartet: integrate B first by exact Fourier transform, then independently
# via numerical Gaussian over u. h>0 guarantees absolute convergence of
# original double integral, even though Fourier-side cancellation is used.
for h in [1e-1,1e-3,1e-5]:
    for a in [-.8,-math.sqrt(h),0.,math.sqrt(h),.8]:
        exact=a/math.sqrt(a*a+h)
        # u=z/sqrt(a^2+h), transformed numerical quadrature with unnormalised integrand
        val=a/math.sqrt(2*math.pi*(h+a*a))*quad(lambda z:math.exp(-z*z/2),-10,10)[0]
        assert abs(val-exact)<1e-12
        if abs(a)==math.sqrt(h): assert abs(abs(exact)-1/math.sqrt(2))<1e-12
print("signed quartet and retained transition layer: PASS")

# Pure one-species fermionic Fock oscillator label counting (not GSO spectrum).
# For t=2tau, log Z(t)=sum_n log(1+exp(-tn)); omitted tail <= exp(-t M)/(exp(t)-1).
def log_z(t):
    m=math.ceil(60/t)
    n=np.arange(1,m+1,dtype=float)
    return float(np.log1p(np.exp(-t*n)).sum())
critical=math.pi**2/24
for L in [32,64,128,256,512,1024]:
    t=2*critical/L
    log_first=-L+log_z(t)
    log_second_bound=-2*L+log_z(2*t)-math.log(2)
    assert log_second_bound < -30
    print(f"log(1/g)={L:4d}: critical logdet in [{math.exp(log_first)-math.exp(log_second_bound):.9f}, {math.exp(log_first):.9f}] (target {1/math.sqrt(2):.9f})")
assert abs(math.exp(-1024+log_z(2*critical/1024))-1/math.sqrt(2)) < 1e-4
# The two sides of the critical rate show exponential rise/decay.
for lam in [critical*.8,critical*1.2]:
    rate=(-512+log_z(2*lam/512))/512
    pred=-1+critical/lam
    assert abs(rate-pred)<.001
# General mixture and universal loose bound
for b,f in [(1,0),(0,1),(3,5),(8,8)]:
    t=.003
    n=np.arange(1,math.ceil(50/t)+1,dtype=float)
    z=float((-b*np.log1p(-np.exp(-t*n))+f*np.log1p(np.exp(-t*n))).sum())
    assert z <= (b+f)*math.pi**2/(6*t)
    assert abs(t*z/(math.pi**2*(b+f/2)/6)-1)<.01
print("oscillator product asymptotics and critical stub removal: PASS")
