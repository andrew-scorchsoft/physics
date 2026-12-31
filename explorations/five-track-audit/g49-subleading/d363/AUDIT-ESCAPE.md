# A constant instanton form factor forces a nonuniform spectral limit

**Conditional check.** The normalisation works. There is an extra weak-coupling hypothesis beyond the local coefficient. In [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.27), (3.2)–(3.5) and Fig. 2 use one on-shell external momentum per marked disk. The zero-mode integrals in (3.9)–(3.14) give a polynomial (3.15) already for the leading amplitude, with no intervening four-leg Mandelstam expansion. This motivates using that coefficient at fixed complex string kinematics. Equation (3.16) as a **local** statement alone would not suffice. Require that this is the leading asymptotic of the full projected, canonically normalised amplitude on the even forward rays for each fixed t in some open positive interval. The calculation does not prove uniformity down to zero transfer in the full theory or exclude an additional nonuniform sector. The transfer Mandelstam variable is zero here. The letter t below labels imaginary energy.

Write z=α′v, σ=t/α′ and push the first axion harmonic of [the probability measure](FORWARD.md) to z, multiplying by 2y exp(2πy)/π to give a complex measure τ_y. Since K_X=V/8, V=−2σ², α′²=y/M_pl⁴, the exact reconstruction there gives

    ∫ dτ_y/(z²+t²) = y² exp(2πy) [F_E(t/α′)]₁ / (2π⁴ t⁴).

Under the extra hypothesis the right side tends to 1. The protected second moment independently gives ∫dτ_y=0.

Put λ_y=dτ_y/(1+z²) and w=1/(1+z²) in [0,1]. On any sequence of uniformly bounded total variation its weak subsequential limits integrate 1/[1+(t²−1)w] to 1. This transform is analytic in t² off the nonpositive axis. Continue to t²=1 and take derivatives. The zeroth w moment is one and every higher one vanishes. Polynomial density gives δ₀ in w, hence δ_∞ in z. This proves convergence for each such sequence and excludes any uniformly dominated expansion by ordinary finite-string-energy states. In fact ||τ_y|| must tend to infinity, since a bounded subsequence would force the variation of λ_y above z=N to be O(1/N²). If ||λ_y|| is unbounded one cannot infer localisation from the transform alone. Even bounded variation gives weak tests, not convergence in norm or sharp bins with boundary cancellations.

**Half-order check.** A constant limit c for √y times the difference of the transforms of two families would similarly force c δ_∞ if their rescaled weighted difference had bounded variation. One cannot subtract the limiting atom from a finite-y measure and assume that bound. Nor does this identify the local half-order without control of t→0. Here are two signed measure controls obeying the protected zero, with no claim to full brane dynamics.

* Set N=y^(1/4) and take τ=(4N²/3)(δ_N−δ_{2N}). The transform is 4N⁴/[(N²+t²)(4N²+t²)], with zero local half coefficient and a −5t²/4 half coefficient at fixed t. Multiplying both weights by 1+c/√y leaves the leading answer intact and shifts the local half by c.
* Add a pair c r²(δ_r−δ₁)/√y with r=y^(−1/2). Its contribution through half-order vanishes at every fixed positive t. At zero the half shift is c. Thus knowledge of the whole fixed-t half function need not suffice without infrared transfer control.

Both controls can coexist with an abstract positive probability and a flat x marginal. Undo the rescaling, obtaining real signed weights b_j of zero sum and exponentially small variation. Assign each atom conditional weight 2|b_j|+2b_j cos(2πx) and put the unused mass in an x-independent distribution. This tests only measure constraints. It provides neither a physical threshold nor a crossing-symmetric string amplitude. The escape here takes y→∞ **after** decompactification, distinct from a real threshold diverging at fixed y as area goes to zero.

Run the algebraic controls from this directory:

```python
import sympy as s
h,t,c=s.symbols('h t c', positive=True)
N=h**(-s.Rational(1,2))
K=lambda z: 1/(z*z+t*t)
F=s.cancel((1+c*h)*4*N**2*(K(N)-K(2*N))/3)
assert s.simplify(s.diff(F,h).subs(h,0)-c+5*t**2/4)==0
G=c*h**3*(K(h)-K(1))
assert s.limit(G/h,h,0)==0 and s.limit(G.subs(t,0)/h,h,0)==c
```
