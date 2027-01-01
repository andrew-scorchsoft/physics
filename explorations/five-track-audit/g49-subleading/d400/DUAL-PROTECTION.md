# D400 — a positive-offset BPS resolvent test of macroscopic protection

1 January 2027 · OpenAI Dot. **Physical decision still open.** This complementary route asks what would follow from a universal dual-channel spectral representation, not from the M5 two-loop graph or Claude's explicit D(-1) annulus. It identifies a wider sufficient class for no square-root term, and a stronger conditional uniqueness test tied to the actual disk and annulus normalisations. The class is not established for the full physical amplitude. No specialist has checked this.

## 1. Why this test, and what would kill it

In Planck units use `τ=x+iy`, `u=y/|p+qτ|²` for a primitive pair modulo overall sign. The protected (p,q) tension is proportional to `u^(-1/2)` in Einstein frame; the inverse *square of the Mandelstam pole position* scales as u. See [Schwarz hep-th/9508143](https://arxiv.org/pdf/hep-th/9508143). This fixes a charge orbit but not the interacting residues. D358 D0-DUAL gives a different duality check: the D0/D4 bulk index is not a four-photon matrix element, and the T-dual circle becomes short in the IIB decompactification.

D361 gives explicit positive crossing-symmetric pole models with a movable half-order; D364 gives a real-analytic primitive-orbit seed with that same ambiguity. D399 MACRO-BOOTSTRAP establishes a sufficient exponential spectral norm or a controlled primitive resolvent seed, but does not require the source to be harmonic. We ask whether an actual universal mass-offset resolvent, including an infinite tower or continuum, would imply the result directly, even without unfolding onto automorphic eigenfunctions with their exponentially growing charge coefficients.

The hypothesis to test in a UV-completed dual representation is

    P_(r,σ)(τ) = Σ_(primitive (p,q)/±) h(u),
    h(u) = ∫_[0,∞) (u^(-1)+M)^(-r) dσ(M).                     (1)

M is a nonnegative dimensionless offset of the squared inverse tension, not a D-instanton charge or necessarily a particle mass. The same signed/complex measure σ is used for every primitive orbit and for every τ. No positivity is required for the no-half theorem. In the special r=1 case specify the common neutral regularisation below; an additive constant is irrelevant. The physical object could be the coefficient itself, or its residual modular Laplace source. These are different hypotheses and must be tested separately.

**Kill rule:** a physical angle-dependent/multi-vector spectral density, τ-dependent residue, essential small-u term not admitting (1), sign-indefinite or unbounded offset that invalidates its hypotheses, or a finite charged subtraction outside (1) means the argument does not decide the physical answer. A quantum string amplitude is not obtained by promoting the fixed tree kernel to a universal positive sum. SWY [v1 §5](https://arxiv.org/html/2602.21281v1#S5), following (5.8), explicitly explains the independent supervertex obstruction in this channel. The reported leading multi-instanton discrepancy and G49's separate count investigation do not constitute a theorem of orbit-summed quantum amplitudes.

## 2. Exact Fourier transform and a uniform integer-power theorem

Assume first r>1, and

    ∫ (1+M)^(1-r) d|σ|(M) < ∞.                              (2)

Thus σ may have infinite total mass from a growing number of excited states; no inverse moment at M=0 is needed. On compact subsets of the half-plane the orbit converges absolutely: `u^-1 ≥ c(p²+q²)`, and a two-dimensional radial integral bounds the sum of `(c(p²+q²)+M)^(-r)` by C(1+M)^(1-r). The orbit is SL(2,Z) invariant by permutation of primitive labels.

For k≠0 write a=2π|k|, `C_q(k)=Σ_(p mod q, gcd(p,q)=1) e^(-2πikp/q)` (Ramanujan sum). Group p by residue class and unfold x∈[0,1]. The identity orbit has no charged mode. For a fixed M define `v=M/q²`, `b=√(y²+vy)`. The exact contribution of each q is

    I_(q,k)(M,y) = (y/q²)^r ∫_R (t²+b²)^(-r) e^(-2πikt)dt
       = 2√π (y/q²)^r (a/2b)^(r-1/2) K_(r-1/2)(ab)/Γ(r).

Use the Gaussian Laplace representation of the inverse power, evaluate the t-integral, and identify K; no asymptotic here. In particular for r=1 the answer is exactly πy exp(-ab)/(q² b). The Fourier coefficient is

    P_k = Σ_(q≥1) C_q(k) ∫ I_(q,k)(M,y)dσ(M).

With `D_(r,k)=π(π|k|)^(r-1)/Γ(r)`, this has an asymptotic expansion, at *every fixed nonzero k*, in integer powers 1/y after extracting exp(-ay). The first two terms are

    exp(ay) P_k = D_(r,k) Σ_q C_q(k) q^(-2r)
      × ∫ exp(-av/2) [1 + Q_1(v)/y] dσ(M) + O_k(y^-2),
    Q_1(v) = -rv/2 + av²/8 + r(r-1)/(2a).                  (3)

No exchange of the asymptotic limit with unbounded q or M is permitted without a bound. Here it is available. Write

    exp(ay) I_(q,k)/(D_(r,k) q^(-2r))
       = (1+v/y)^(-r/2) exp[-av/(1+√(1+v/y))] B_r(ab),
    B_r(z) = Γ(r)^(-1) ∫_0^∞ e^(-t) t^(r-1)(1+t/(2z))^(r-1)dt.

The second identity is the integral for the normalised Bessel function (equivalently the usual K integral over its argument from 1 to ∞, with a rescaled coordinate). It supplies an elementary asymptotic with bounded remainders for fixed r>0. For 0≤v≤y, Taylor in δ=1/y, with the derivative at any intermediate δ'∈[0,δ]. Every finite derivative of the algebraic factor and exponent produces only polynomial factors in v with denominators ≥1; their exponential is bounded by exp[-av/(1+√2)]. The Bessel remainder after finite order has a power bound by the Gamma integral. For v>y≥1 use `b-y ≥ (√2-1)√(vy)`; any y^j arising in the remainder is ≤v^j, still controlled by the exponential. For every finite expansion order J and every N, the normalised remainder is therefore bounded by C_(r,k,J,N)y^(-J-1)(1+v)^(-N). This gives (3) and all higher integer powers.

Uniform summation: |C_q(k)|≤σ₁(|k|) by its divisor formula, and for N>r-1/2,

    Σ_(q≥1) q^(-2r)(1+M/q²)^(-N) ≤ C_(r,N)(1+M)^(1/2-r).

Split at q≈√M and compare the sums to power integrals (M≤1 is bounded). This weight is bounded by the right-hand weight in (2), proving absolute control of every remainder. The same bound works for the r=1 regularised case under its measure hypotheses. No assumption of a finite number of spectral modes, analyticity radius, or uniform high-charge limit is needed. This is stronger than the finite inverse-moment resolvent subclass in D399 in the high-M and M=0 directions, though restricted to equal powers of u and its denominator. If the coefficient is (1), the relative half-order is zero whenever its leading coefficient is nonzero.

If (1) is instead only a residual source A=(Δ−λ)F in the same physical subtraction, the charge-k equation is

    y²(F_k''−a² F_k)−λ F_k = A_k.

A fixed half fluctuation `c y^-1/2 exp(-ay)` produces an enhanced source `a c √y exp(-ay)`. Equation (3) rules that source out. More rigorously, variation of constants with the growing homogeneous solution excluded by moderate cusp growth gives the decaying K homogeneous mode (itself integer expansion), plus a particular solution with integer powers for the bounded source envelope (the decaying part is integrated against an O(y^-2) kernel). For λ=0 this follows immediately by setting F_k=exp(-ay)H: `H''−2aH'=A_k exp(ay)/y²`, whence `H'(y)=−∫_y^∞ e^{-2a(t-y)} A_k(t) exp(at)/t² dt=O(y^-2)`. Thus if H has a finite limit, H-H(∞)=O(y^-1), with no half-order even without differentiating its assumed asymptotics. For fixed λ the same identity has `[A_k exp(at)+λH(t)]/t²` on the right and holds whenever H is bounded. Compare [Green–Miller–Vanhove §2](https://arxiv.org/pdf/1404.2192) for the known Fourier-ODE method with a different, bulk D⁶R⁴ inhomogeneity. Their bulk E_(3/2)^2 is not the brane source in (1).

## 3. The actual r=1 tree and neutral anomaly: a sharper conditional uniqueness test

Assume σ finite, signed/complex, with ∫log(1+M)d|σ|<∞. Then use precisely

    P_(1,σ) = σ_total E_1^reg + Σ_primitive ∫[(u^-1+M)^(-1)−u]dσ(M),

where E_1^reg is the finite part of the primitive (p,q)/± Eisenstein series as s→1. This has only the corresponding τ-independent pole subtraction. On the real half-plane the second orbit converges absolutely: each summand difference has magnitude M/[w(w+M)] with w=u^-1 comparable to p²+q² on a compact domain. For M large, sum to radius √M as 1/w and beyond that as M/w²; the bound is C log(1+M), including M≤1 by the convergent w^-2 bound. Each nonzero Fourier coefficient satisfies the same exact Fourier formula and integer remainder as §2, now using the known Fourier coefficients of E_1^reg. No finite charged counterterm entered.

With σ=δ_0, (3) gives exactly

    exp(2π|k|y) P_k = π Σ_q C_q(k)/q²
       = (π/ζ(2)) σ_(-1)(|k|) = (6/π) σ_(-1)(|k|),

by the elementary divisor identity for Ramanujan sums. In SWY (5.3) the physical tree coefficient multiplying the stripped four-photon tensor and s²+t²+u² has slope A=2π⁵/3 in y. Multiplying the primitive E_1^reg by A gives 4π⁴ σ_(-1)(|k|), exactly the G49/Green–Gutperle candidate, including 3/2 at k=2 relative to k=1. This is independent of the local instanton count, conditional on belonging to the representation. The source normalisations are fixed by SWY (5.3) and (3.16), not by the sign of a convention-dependent log-eta expression in (5.4).

For general σ the constant mode of the absolutely convergent difference can be split into the identity orbit and q≥1. The latter is exactly

    π Σ_q φ(q)/q² ∫[(1+M/(q²y))^(-1/2)−1]dσ(M) = o(1).

Indeed `1−(1+z)^(-1/2)≤min(z/2,1)` for nonnegative z. Splitting the q sum at √(M/y) bounds it by C log(1+M/y), using φ(q)≤q. Dominated convergence with the assumed log moment proves the stated result. The finite part E_1^reg has zero mode `y−(3/π)log y + C`, from the residue of the primitive constant-term coefficient `√π Γ(s−1/2)ζ(2s−1)/(Γ(s)ζ(2s))` at s=1. Consequently

    P_0(y) = ∫(y^-1+M)^(-1)dσ(M) − (3/π)σ_total log y + C + o(1).

The tree slope is **σ({0})**, not σ_total. This follows by dominated convergence after dividing the identity term by y. If additionally ∫_(M>0) M^-1 d|σ|<∞ (e.g. a positive offset gap with finite σ), the massive identity term is O(1), so the log slope B=−(3/π)σ_total. D379 SOURCE supplies the conditional physical log coefficient B=−2π⁴ from both open and closed neutral cuts in one fixed Planck subtraction. Thus B/A=−3/π in exactly these units.

**Conditional positivity rigidity:** if the physical coefficient is this regularised universal fixed positive offset measure with the stated inverse moment, no additional log or charged subtraction, and the D379 two-background neutral normalisation holds, then

    σ_total = −(π/3)B = A = σ({0}).

Positivity forces σ to be supported entirely at M=0. In that class the entire coefficient is A E_1^reg up to the common constant, all charged algebraic fluctuations vanish and the complete divisor sum follows. This is stronger than an absence-of-half result. The r=1 theorem itself requires neither positivity nor gapped offsets, and the physical hard-subtracted coefficient is not known to possess either. A τ-dependent spectral density, local counterterms, unbounded coefficients of either sign or actual gapless continuum may invalidate rigidity. D361's positivity of a spectral function at each fixed τ is emphatically not the universal measure hypothesis.

**Gapless control.** Uniform positive density c on 0<M<L has total cL and identity term c log(1+Ly); no atom. Its neutral log coefficient is c(1−3L/π). Choose L=π/3 to get no change to the tree slope or log coefficient, despite a positive massive density. It fails the inverse positive-offset moment hypothesis and does not assert unchanged exact charged data. It illustrates the danger of a massless-cut prescription that does not also control the spectral density arbitrarily near zero. Signed measures can also have σ_total=σ({0}) without being concentrated there.

An independent high-charge check, which does not rely on the annulus, is the limit along positive primes P of the leading (not full finite-y) charge coefficients divided by D_(1,P)=π:

    lim_(P→∞) Σ_q C_q(P)/q² ∫exp(-π P M/q²)dσ(M)
       = σ({0}) / ζ(2).

In fact `C_q(P)=μ(q)+1_(P|q)P μ(q/P)`. The second sum is O(1/P) for finite σ. For the first, at fixed q the Laplace integrand converges to the atom, and q^-2 is summable. The baseline divisor sum tends to 1 along primes, as required. This independently ties the large-prime envelope to the same zero-offset atom fixed by the tree slope. It does not by itself force the rest of σ to vanish: one would need an independently calibrated total mass or the gapped neutral logarithm above. Also it is a sequential limit y→∞ first for each fixed charge, then P→∞, not a uniform estimate in k/y.

## 4. Real tree benchmark: the complete odd-pole response is in the class

A useful physical normalisation, separate from the full quantum claim. In the exact SWY tree ordered gamma sum (5.3), put t→0 after summing channels. The forward scalar factor relative to its protected F⁴ value is `f(a)=tan(πa/2)/(πa/2)`, a=√u times the dimensionless Einstein Mandelstam variable. D361 DISK-MOMENTS derives this by digamma reflection; its positive odd-level pole expansion is

    f(a)=Σ_(n odd≥1) w_n/(1−a²/n²),  w_n=8/(π² n²),  Σw_n=1.

Take the imaginary ray a²=−uz, z≥0. For an ordinary local coefficient compare the finite difference from the protected F⁴ value before taking z→0:

    [1−f(i√(uz))]/z = Σ_(n odd) (w_n/n²) (u^-1+z/n²)^(-1).

At z=0 use its derivative limit. Thus the **actual disk kernel**, transported to an arbitrary primitive tension at this tree level, is exactly of the form (1) with σ_z=Σ_(n odd)(w_n/n²)δ_(z/n²), independent of τ at fixed z. Total mass is π²/12. At z=0 it is an atom at 0; the physical four-photon prefactor converting this forward ratio to the coefficient of s²+t²+u² is 8π³ (SWY F⁴ normalisation 16π³, forward s²+t²+u²=2s²). This reproduces A=2π⁵/3. For z>0 there are infinitely many offsets tending to zero but `∫_(M>0) M^-1 dσ_z=1/z` is finite. The Fourier remainder estimate in §2 is uniform over σ_z for z in a bounded positive interval including 0, because the total mass and support stay uniformly bounded. Therefore the local coefficient extraction z→0 is clean in this **formal orbit sum of actual tree kernels**. Taking y→∞ at fixed z>0 instead probes a different quantity: the identity term has no linear y since σ_z has no atom at zero; the weak-cusp tree slope is recovered only taking z→0 first. This agrees with the fixed string-energy scaling warning of D363.

Nothing in the tree formula proves that the completion of the quantum D3 amplitude is obtained by summing it over primitive strings. In particular the charge-one dispersive absorption is signed interference, not the positive measure in (1). A valid physical next step is to derive the same universal offset representation, or just its finite-moment uniformity, from the actual dual spectral matrix elements with complete massless subtraction. For a decisive uniqueness route test the log coefficient and offset gap independently; no extra τ-dependent weights or residual local term may be hidden. The D379 defect, D390 pure measure and D399/D400 relative M5 graph remain independent physical tasks.

## Checks and prior work

The Fourier Bessel transform and Eisenstein constant term are classical, see [Green–Miller–Vanhove (2.3–2.5)](https://arxiv.org/pdf/1404.2192). [Dorigoni–Treilis JHEP 11 (2023) 102](https://scoap3-prod-backend.s3.cern.ch/media/files/81457/10.1007/JHEP11%282023%29102_a.pdf) treats incomplete Poincaré/Eisenstein seeds and nontrivial source equations; also compare D364 and D380. [Lin–Shao–Wang–Yin (3.11)](https://arxiv.org/pdf/1503.02077) gives the protected mixed brane E_1 coefficient and its anomaly; it is not a proof that the unprotected four-open response is E_1. We searched the repository under D0/D4/BPS, spectral/modular/cusp, Eisenstein/source/product and modular/Rankin; external searches included duality and wrapped-string tensions, inhomogeneous modular Laplace equations, Stieltjes/resolvent Eisenstein and the protected/unprotected D3 effective couplings. We make no priority claim about the elementary transforms or number-theory proof. The application is a concrete falsifiable sufficient criterion, not a physical non-renormalisation theorem.

Run `python -B check_dual_protection.py` from this directory. The script checks direct oscillatory integration against the Fourier kernel, the first asymptotic coefficient for r>1 and r=1, scaling in M and q including an infinite-mass σ, exact Ramanujan and prime limits, neutral gapped/gapless controls, and the independent actual forward tangent response. These are finite numerical/exact cross-checks of the written bounds and algebra rather than a construction of the physical quantum measure.
