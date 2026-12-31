# Independent hostile check of D361 modular odd-tower model

**Decision:** mathematical construction passes within its stated forward/crossing-pole assumptions. Not a physical string amplitude; no nonperturbative unitarity, actual finite-coupling stable massive-pole spectrum, string Regge behaviour, massless brane/bulk cuts, common finite hard subtraction or nonlinear supersymmetric completion was proved. No specialist review.

The independent spectral-moment route in SPECTRAL.md used moving common toy supports; this stronger construction uses a prescribed abstract primitive tension-lattice tower and preserves its pole positions. The two models need not fit the physical string spectral measure. My check reads MODULAR.md and derives its constants, tower bound and residues independently.

## 1. Global positivity margins

In the reduced domain a=√3/2, y≥a, t=|q|≤t*=exp(−2πa). The absolutely convergent log-eta product remainder has bound

```
 |−4 Σ log|1−q^n|| ≤ 4 Σ t^n/(1−t^n)
                     ≤ 4 t*/(1−t*)² = B.
```

The scalar f/y=π/3−(log y)/y+remainder/y. For y≥a the function (log y)/y has maximum 1/e and minimum log(a)/a; hence the proposed two bounds are correct. The absolute modular deformation bound is obtained from E_(25/2)≥y^(25/2), |Δ|≤t*exp(24t*/(1−t*)), and |E4|≤1+240 ζ(3) Σ n³t*^n; σ₃(n)/n³≤ζ(3). The series identity uses Σ n³t^n=t(1+4t+t²)/(1−t)^4. All estimates preserve the correct factor two in Δ conjugate E4³ + its conjugate. With ζ(3)<1.203,

```
 a=.866025403784439, t*=.00433342050998313
 B=.0174848924826952, C=.124996695412089
 π/4 × [π/3−1/e−(B+.1C)/a] = .506342206208483
 π/4 × [π/3−log(a)/a+(B+.1C)/a] = .980109413220668
```

Thus .50<r/y<.981 (|ε|≤.1) is valid with margin. No cusp compactness assumption. f and H themselves are real modular scalars; all-charge Fourier matching already has the precise proof in R755, and my check below independently uses their series at sample y.

For primitive pairs γ=(m,n) modulo sign, xγ=y/|m+nτ|². Under τ'=(aτ+b)/(cτ+d), the charge transforms by (m,n)=(d m'+b n',c m'+a n'), an integer determinant-one bijection preserving the primitive lattice and the common-sign quotient. Then xγ(τ)=xγ'(τ'). In the reduced domain all nonzero integer |m+nτ|≥1: |n|≥2 gives |ny|≥√3, n=0 follows from |m|≥1, and |n|=1 follows because the closest horizontal translate of τ to 0 has norm ≥|τ|≥1. The primitive pair (1,0) attains x=y.

Write L_s=E_s/y^s=Σγ|m+nτ|^(−2s). L_s≥1 and decreases with s; log-convexity follows from Hölder, even at the seams when several xγ=y. For L₂ use half the full unprimitive lattice. For each n≥1, the m-row of (A²+(m+offset)²)^(−2) is bounded by 2A^(-4)+2∫₀∞(A²+x²)^(-2)dx=2A^(-4)+π/(2A³), using two monotone one-sided sums. Sum n with A=ny, add ζ(4) from n=0, and replace y by its minimum a. This gives L₂≤7.83991780047132<8. For P=512, convex secant slope yields log(L_(P+1)/L_P)≥−log 8/(P−2); exponentiation gives X/y≥.995930964693756. Upper X/y≤1 as it is a weighted mean of xγ/y. These prove 0<r/X<1 with strict margin, and r/X>.5>b=.062807004928485. The resulting W=(r/X−b)/(1−b) is in (0,1) with a margin (e.g. using conservative quoted bounds, W>.466 and W<.985). No choice of favourite charge at a seam. The fixed gap parameter y is only the largest x on this chosen representative domain, not a global smooth formula for a physical threshold.

## 2. Full disk pole residue, including even-level cancellation

With a+b+c=0 and generic fixed b, set a→k positive integer. The Γ(-a) factor has residue (−1)^(k+1)/k!, and the two other gamma ratios reduce exactly by Γ(z+1)=zΓ(z) to

```
 Γ(−b)/Γ(1−k−b) = (−1)^(k−1) Π_{j=1}^{k−1}(b+j),
 Γ(−c)/Γ(1−k−c) =              Π_{j=1}^{k−1}(b+j).
```

The (b,c) term is regular generically. Therefore

```
 Res_{a=k} T = −(2/π²)(−1)^(k+1)/k!
              ·[1+(−1)^(k−1)] Π_{j=1}^{k−1}(b+j).
```

Even k cancel exactly, odd k remain. For k=1 this is −4/π² independent of b, so w0 P1 (w0=8/π² and Res P1=−1/2) has exactly the same residue. Symmetry cancels the same level in each channel. The a=0 pole also vanishes because the two ratios are −1/b and +1/b. This is stronger than inferring the pole tower from the forward amplitude alone. The level-one replacement rescales *all* angular residues at that level by one positive factor and the rest by another, provided the starting tree residue positivity is assumed. At coinciding pole levels from distinct charges the positive sums add, not cancel. It does not impose actual three-point couplings across charges or widths.

At forward b=0, the divergent Γ(-b) terms cancel before taking b→0. The gamma reflection/digamma identity gives the regular T(a,0,−a)=tan(πa/2)/(πa/2). Its partial-fraction sum follows by logarithmic differentiation of cos(πa/2)=Π_(odd k≥1)(1−a²/k²): w_k=8/(π²k²). The weight sum and first x-moment of one tower follow independently from the odd zeta sums, 1 and π²/12. P1 forward =1/(1−a²) directly. Thus removal of first pole and normalisation of remaining moments are exact.

The number of poles in any bounded s-region at fixed τ is finite: s²≤S² implies xγ≥1/S² and odd k≤S√xγ, hence finitely many charges and levels. On compact τ sets xγ is uniformly bounded by a constant times (m²+n²)^(-1); E_P converges normally, and for sufficiently small xγ the kernel is analytic uniformly at given bounded external momenta away from poles. Thus the sum of crossing-pole functions defines the stated meromorphic model locally, preserving crossing; it is not necessary to interchange a divergent sum at a pole.

## 3. Fourier audit

The standard eta series gives f_k=2σ_−1(k)e^(−2π|k|y), and Δ=q+O(q²) with E4³=1+O(q) gives H_1=y^(-1/2)e^(−2πy)(1+o(1)). The latter also follows rigorously for every fixed charge from the R755 weighted norm. At fixed k, the perturbative component of the nonholomorphic denominator has relative O(y^(1−2s)) and its charge-changing terms, after factoring y^s, are O(y^(-s)e^(−2π|k|y)) times fixed coefficients. Therefore denominator inversion cannot turn the deformation into a leading harmonic; the zero mode of H first begins at paired-instanton size O(y^(-1/2)e^(−4πy)). Multiplication by π/4 leaves relative charge-one half coefficient ε/2 exactly, while the perturbative sector is unchanged. In contrast, the W reweighting itself has an axion-dependent denominator and need not preserve higher moment Fourier data; the first moment is exactly r by construction, not by asymptotic cancellation.

In the forward measure infinitely many interior xγ/k² points have positive weight. Therefore every finite Hankel/localising matrix mentioned is strictly positive by integration of a nonzero polynomial square over these infinitely many distinct points (excluding the support endpoints where a weight vanishes). This confirms no unwanted finite moment saturation. It is not a substitute for exact physical spectral information.

## 4. Reproduction and remaining scope

See check_d361_modular_audit.py. It evaluates independent global constants, the exact gamma recurrence residue by symbolic polynomial tests at k=1..12, the forward reflection identity and first residue using numerical gamma near the corresponding poles, and independently checks charge-lattice modular reindexing on rational complex points. The earlier check_d361_spectral.py uses a separate explicit nonholomorphic Eisenstein Fourier implementation that already verifies modular S,T invariance and the half-order coefficient of H in a bounded reweighted toy.

This confirms the mathematical positive crossing-pole model with prescribed tree-like primitive tension-lattice pole locations, exact F⁴, no D²F⁴, all leading D⁴F⁴ harmonics and either half-order sign. Physical D3 data may include known higher residues, exact nonforward asymptotics and gapless continuum; none are inferred to match. One cannot claim that the physical model has genuine positive isolated poles at finite coupling rather than resonances. The original note already acknowledges these failures. No hidden equality fixing the actual half-order emerged. No novelty claim made about classical disk identities or moment theory.
