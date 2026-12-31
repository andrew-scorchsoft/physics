# D364 addendum — radial orbit deformation preserving every fixed leading charge

**Pure mathematical construction**, distinct from the explicit two-exponential seed in ORBIT-SOFT. It is not a physical string-state amplitude or a positivity claim. It meets all leading Fourier and perturbative tests at once and removes the spurious neutral action below 4π, but imposes no complete higher neutral-action transseries or nonlinear dynamics.

## 1. Laplace seed and leading coefficient at any fixed charge

Take a real C³ function L on [0,∞), with L(0)=0, L'(0)=α≠0, and L plus three derivatives of at most linear growth. Let

`g(w)=∫_0^∞ exp(−w t)L(t)dt`, `F_raw(u)=exp(−π/u) g(1/u)`.

The integral is holomorphic for Re w>0. Two integrations by parts yield `g(w)=[α+∫e^-wt L''(t)dt]/w²`, hence `g=O(|w|^-2)` uniformly when Re w is bounded below by a positive constant, and `g(w)=α/w²+O(|w|^-2/(Re w))` for Re w→∞. The polynomial growth gives `g(w)=O((Re w)^-1+(Re w)^-2)` near the origin. Thus the seed decays with `exp(-π/u)` at small positive u and grows at most O(u²) at large u. The latter growth will be cured below; for each finite τ the primitive orbit still converges, since q≥1 samples bounded u and large lattice rows sample small u.

Let `I_{q,k}` be the Fourier integral in ORBIT-SOFT. Fix a positive integer k. For q²<k shift the contour `x=−iy+X+id` with fixed d>0 and y>d. The pole at x=−iy lies below the contour. g(1/u) is analytic in between since Re(1/u)>0. With `z=X+id`,

```
w=1/u=q²(−2iz+z²/y),
e^(−πw−2πikx) = e^(−2πky) e^(−2πi(k−q²)z) e^(−πq² z²/y).
```

There is no crossed singularity and Gaussian decay at the horizontal ends. On the new line Re w≥q² d for y sufficiently large, and factorizing `(x−iy)(x+iy)` gives `|w|≥q²|z|`. Thus the integrand after stripping `e^−2πky` is bounded by an integrable constant times `(X²+d²)^−1`; the constant may depend on fixed k,q,d. Dominated convergence and Fourier inversion of `g(2q²(d−iX))` now give exactly

`lim_(y→∞) e^(2πky) I_{q,k} = (π/q²) L(π(k/q²−1))`.

Indeed `g(2q²(d−iX))` is the positive-frequency transform of `e^-2q²dt L(t)`, which is integrable and continuous at the positive inversion point. Its Fourier transform is integrable by the two integrations by parts. The phase shift factor `e^{2π(k−q²)d}` cancels the damping at the inversion argument, and changing frequency from 2q²X to X gives π/q². For q²=k the same fixed-d argument gives L(0)=0, including continuity at the origin after extending L=0 for negative t. For k=q=1 the stronger shifted √y contour of ORBIT-SOFT applies with `g(w)=α/w²+O(|w|^-2/(Re w))`; it yields

`I_{1,1}(y) = e^(−2πy)[(πα/2)y^-1/2+O(y^-1)]`.

For q²>k the contour saddle is x=R−iky/q², above −iy. Completing the square gives `exp[-πy(q²+k²/q²)] exp[-πq² X²/y]`. On this contour Re w≥q²y(1−k²/q⁴)>0 and u bounded by its reciprocal. For fixed k and all q sufficiently large the factor in parentheses exceeds 1/2, so `I_{q,k}=O(q^-5 y^-3/2 exp[-πy(q²+k²/q²)])`. The finite number of q²>k below that threshold also have exponent strictly larger than 2πk (AM–GM strict inequality). Therefore all contribute exponentially less at fixed k; sum converges absolutely even using |R_q(k)|≤q. The charge-leading coefficient is exactly the **finite** sum

`lim e^(2πky) [P_Fraw]_k = π Σ_(q²<k) R_q(k) L(π(k/q²−1))/q²`.

This formula is not asserted uniform in k as k→∞. It is sufficient to preserve every fixed charge separately.

## 2. Recursive real L annihilating all those finite sums

Use dimensionless coordinate z=t/π and write `l(z)=L(π z)`. Take a C³ base `l(z)=z(1−16 z²)^4` on 0≤z≤1/4 and zero outside that interval, so α=1/π, or multiply by any real desired coefficient. Use a fixed C³ bump `b(z)=(1−64 z²)^4` for |z|≤1/8, zero outside, with b(0)=1 and |b|≤1. Coefficients at positive integers are assigned in increasing n:

`l(n)=−Σ_(q≥2,q²<n+1) R_q(n+1) l((n+1)/q²−1)/q²`.

Add `l(n)b(z−n)` to the function at each step. Every argument on the right is nonnegative and at most `(n+1)/4−1 < n/4`, so it is already determined and no later bump can change it. The supports of all bumps are disjoint, locally finite; hence the infinite construction is C³ and l(0)=0, l'(0)=1. To check growth inductively, if `|l(z)|≤C(1+z)` on previously fixed supports, then the new height obeys

`|l(n)|≤C(n+1)Σ_(q≥2)|R_q(n+1)|/q⁴ ≤ C(n+1)(ζ(3)−1)`.

Since ζ(3)−1<0.203 and `1+z≥n+7/8` on the nth support, the same growth bound holds there and globally. A sufficiently large C bounds the initial bump. The first three derivatives of every fixed-width translated bump have bounded maxima proportional to its height, so have the required polynomial growth. The exact q=1 term is l(k−1); setting n=k−1 makes the finite sum in §1 vanish for every k≥2, while k=1 had no q²<k to begin with. Thus all nonzero Fourier-charge leading envelopes of the raw orbit deformation tend to zero. The k=1 half correction remains πα/2 = 1/2 for this base. This is a genuine existence proof, not a finite interpolation claim: exact rational tests only illustrate the constructive induction.

## 3. Fix weak seed and neutral mode without changing any fixed charge

The raw seed may grow O(u²) at u→∞. Set `w(u)=exp[-B e^-Cu/u²]` with B>0, C>4π, and

`F0(u)=(1−w(u)) F_raw(u)`.

As u→∞, `F0=O(e^-Cu)` because `1−w=O(e^-Cu/u²)`; as u→0, its difference from raw is superflat `O(exp[-B/(2u²)])`. The real-axis absolute Fourier integral bound used in ORBIT-SOFT then implies no change to **any** fixed k leading or half coefficient. This step does not require shifting the contour through the new essential function.

Define T and S of F0 as in ORBIT-SOFT and `F_final=F0−w S_(F0)`. To verify existence and real analyticity, set z=u+s² in the T integral. On a fixed sector |arg z|<π/8, `F0(1/z)=(1−exp[-B e^-C/z z²]) e^-π z g(z)`. At z→0 in this sector, `g=O(|z|^-2+|z|^-1)` and the first factor is O(|z|² exp[-C Re(1/z)]), so the product is bounded. At large z there, Re `[e^-C/z z²]` is bounded below by a positive constant times |z|², since |arg z²|<π/4 and the exponential tends uniformly to 1. Thus the first factor is bounded and the product is O(|z|^-2 exp[-π Re z]); on an intermediate closed sub-sector compact annulus it is bounded by continuity. It follows that T is holomorphic locally in a sub-sector around the positive u axis by dominated integration over s and the principal sqrt u. The q series converges normally there since q²u stays in the sector, and the bound `|T(u)|≤C √|u| exp[-π Re u]` gives `S=O(1)` near zero uniformly in a sub-sector (use φ(q)/q≤1 and sum Gaussian). On large positive real u the stronger T bound is `O(u^-3/2 e^-πu)`, hence the same for S. The seed and orbit of F_final are real analytic by the locally normal lattice convergence argument in ORBIT-SOFT, with all complexified u_{p,q} arguments uniformly in a sufficiently small sector. In particular no nonanalytic τ cutoff is needed even though L itself is only C³.

The final neutral mode is exactly `F0(y)+(1−w(y))S_(F0)(y)−S_(w S_(F0))(y)`. Its first two terms are O(poly e^-Cy), C>4π; the last term is super-exponentially small since w S is superflat at small u. Thus all perturbative pieces remain unchanged and there is no added neutral exponential at action below 4π. Higher neutral actions need not have the physical allowed form. The same small-u absolute bound shows compensator charged modes are super-exponentially small for *each* fixed k (in fact an absolute bound independent of k). All leading charge envelopes still vanish after both operations, and the charge-one half shift is still πα/2. Multiplication by arbitrary real ε can now change this half contribution while preserving baseline weak perturbative and all instanton leading data in the radial ansatz; it says nothing about actual positive string spectrum, unitarity, or nonlinear supersymmetry.

This yields a strict mathematical obstruction to inferring the answer from a radial primitive-orbit representation with known perturbative seed asymptotics and all fixed-charge leading coefficients alone. Additional restrictions on the analytic seed or the actual strongly coupled dual spectrum are essential. The construction is more general than the explicit two-exponential seed, not claimed natural from world-sheet dynamics. No full transseries constraints beyond those named are imposed. No novelty priority claim.
