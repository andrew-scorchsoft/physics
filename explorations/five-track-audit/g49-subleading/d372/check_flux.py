"""D372 compact-volume BPS analyticity, branch counterexample, lattice tail tests."""
import sympy as s
import numpy as np
import mpmath as mp
b,u,B=s.symbols('b u B',positive=True)
R=(1+b*b+u)**2-4*u*b*b
z=s.symbols('z')
assert s.factor(R.subs(b*b,z)-((z+1-u)**2+4*u))==0
d=4*b*b/(1+b*b+u+s.sqrt(R))
# derivatives of BPS defect at origin, exact volume dependence
for power,target in ((2,2/(1+u)),(3,0),(4,-2/(1+u)**3)):
    coeff=s.simplify(s.diff(d,b,power).subs(b,0)/s.factorial(power)-target)
    assert coeff==0
assert s.simplify(s.limit(d,u,0)-2*b*b/(1+b*b))==0
print("BPS finite-volume coefficients through b^4 exact, cubic zero.")
# Analytic even joint model with a nonanalytic cubic at its branch minimum.
r=(-2+s.sqrt(4+24*B*b))/(6*B)
V=r*r-2*b*r+B*r**3
assert s.series(V,b,0,4).removeO().expand()==-b*b+B*b**3
print("Even rotationally invariant retained-field potential admits |b|^3 branch term.")
assert s.series(s.atan(b),b,0,4).removeO()==b-b**3/3
# Independent finite-lattice estimates for f_a in d4.
# Check near-origin mass bounds over shrinking cutoffs with spacing Δ<=δ.
for aa in (1,2):
    print("a =",aa,"near-origin Δ^4 sum p^-a / δ^(4-a)")
    for j in (3,5,9):
        # δ/Δ = j; dimensionless shell count independent of δ
        axes=np.arange(-j,j+1)
        nn=np.meshgrid(axes,axes,axes,axes,indexing='ij')
        d2=sum(v.astype(float)**2 for v in nn)
        mask=(d2>0)&(d2<=j*j)
        ratio=np.sum(d2[mask]**(-aa/2))/j**(4-aa)
        assert ratio<15
        print(j,ratio)
# Uniform complex branch in |b|<1 via rationalized formula,
# compare direct defect with rationalization at moderate volumes.
mp.mp.dps=55
for uu in (mp.mpf('1'),mp.mpf('.1'),mp.mpf('1e-5')):
    for bb in (mp.mpf('.3'),mp.mpc('.4','.2'),mp.mpc('.1','.7')):
        rr=(1+bb*bb+uu)**2-4*uu*bb*bb
        direct=(1+bb*bb+uu-mp.sqrt(rr))/uu
        stable=4*bb*bb/(1+bb*bb+uu+mp.sqrt(rr))
        assert abs(direct-stable)<mp.mpf('1e-47')
print("Independent complex rationalizations agree.")
