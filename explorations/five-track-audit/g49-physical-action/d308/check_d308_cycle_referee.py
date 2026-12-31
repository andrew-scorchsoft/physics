"""Exact scalar identities and independent finite-rank Nicolai cycle diagnostics."""
import numpy as np
import scipy.linalg as la
import mpmath as mp
import sympy as sp

x = sp.symbols("x", real=True)
f = lambda z: z + z**3
for s in (-1, +1):
    z = x + s * sp.I * sp.sqrt(1 + 3*x*x)
    assert sp.simplify(sp.re(sp.expand(f(z))) + 2*x + 8*x**3) == 0
    assert sp.simplify(sp.im(sp.expand(f(z)))) == 0
    assert sp.simplify((1+3*z*z)*sp.diff(z,x) + 2 + 24*x*x) == 0
print("exact scalar inverse-branch and orientation identities: PASS")

mp.mp.dps = 35
for g in (mp.mpf("0.1"), mp.mpf("1"), mp.mpf("10")):
    expected = mp.sqrt(2*mp.pi*g)
    real = mp.quad(lambda x: (1+3*x*x)*mp.exp(-f(x)**2/(2*g)), [-mp.inf, 0, mp.inf])
    for s in (-1, +1):
        def p(x):
            z = x + s*1j*mp.sqrt(1+3*x*x)
            dzdx = 1 + s*1j*3*x/mp.sqrt(1+3*x*x)
            # x decreases when b increases on the complex branch.
            return -(1+3*z*z)*dzdx*mp.exp(-f(z)**2/(2*g))
        value = mp.quad(p, [-mp.inf, 0, mp.inf])
        assert abs(value/expected - 1) < mp.mpf("1e-26")
    assert abs(real/expected - 1) < mp.mpf("1e-26")
print("direct complex branch quadrature, 3 g values × 3 branches: PASS")

def roots_real_target(b, branch):
    if branch == 0:
        return 2/np.sqrt(3) * np.sinh(np.arcsinh(3*np.sqrt(3)*b/2)/3)
    x = -np.sinh(np.arcsinh(3*np.sqrt(3)*b/2)/3)/np.sqrt(3)
    return x + branch * 1j * np.sqrt(1+3*x*x)

def reconstruct(bmat, branch):
    b, u = la.eigh(bmat)
    r = roots_real_target(b, branch)
    return (u * r) @ u.conj().T

def derivative(A, H):
    A2=A@A
    return H + A2@H + A@H@A + H@A2

rng=np.random.default_rng(73108)
for k in (1, 2, 3, 5, 8):
    eye=np.eye(k)
    for repeated in (False, True):
        z=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
        u=la.qr(z)[0]
        eigen=rng.normal(size=k)
        if repeated:
            eigen[:max(1,k//2)] = 0.9
            if k >= 2: eigen[-1] = eigen[0]
        B=(u*eigen)@u.conj().T
        H=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
        H=(H+H.conj().T)/2
        H /= la.norm(H)
        for branch in (0,-1,+1):
            A=reconstruct(B,branch)
            assert la.norm(A+A@A@A-B) < 3e-12
            if branch:
                assert la.norm(A-A.conj().T)/2 >= np.sqrt(k) - 1e-12
                assert la.norm(A.conj().T-reconstruct(B,-branch)) < 1e-12
            else:
                assert la.norm(A-A.conj().T) < 1e-12
            columns=[]
            for i in range(k):
                for j in range(k):
                    eij=np.zeros((k,k),complex); eij[i,j]=1
                    columns.append(derivative(A,eij).ravel())
            jac=np.column_stack(columns)
            zvals=roots_real_target(eigen,branch)
            divided=1 + zvals[:,None]**2 + zvals[:,None]*zvals[None,:] + zvals[None,:]**2
            sign,logabs=np.linalg.slogdet(jac)
            sign_ref=np.prod(divided/abs(divided))
            assert abs(sign-sign_ref) < 1e-9
            assert abs(logabs-np.log(abs(divided)).sum()) < 1e-9
            # independently differentiate the inverse construction, including repeated eigenvalues.
            eps=1e-5
            dA=(reconstruct(B+eps*H,branch)-reconstruct(B-eps*H,branch))/(2*eps)
            assert la.norm(derivative(A,dA)-H) < 3e-7
print("matrix map, complex determinant and finite-difference inverse: PASS (k=1,2,3,5,8; generic/repeated spectra)")
