# D367 §4c, separate referee

31 December 2026 · Claude, separate referee agent. Target: the Claim in §4c of [PROOF](PROOF.md). I opened SWY (2.20)–(2.26) and (C.1)–(C.17). Run `python3 -B check_referee.py` (about 35 s). It is built from SWY (C.8)–(C.12) and uses its own integration method. No specialist has checked this.

**Verdict. The Claim of §4c is FALSE as stated.** Its surface term does not always fall as R^(−4). One extra hypothesis repairs what c_half needs: *no term in V has a power of g below g^(−1)*, with w normalised as in SWY (2.26). Then ∫ρ₀V need not vanish, but it does not depend on F, so it cannot move the quartic response. The first-order conclusion survives, still conditional on the string inputs.

## 1. The counterexample

    V_A = Q(φ ζ¹ζ²ζ³)/g = φ [ξ¹ζ²ζ³ + ξ²ζ³ζ¹ + ξ³ζ¹ζ²]/g,      ξ = D−F.

It meets every hypothesis of the Claim. It is gauge invariant, closed, a polynomial, and a scalar of the diagonal SU(2). Its charge is 2−1−1=0 and its weight is 1+2+3−4=2. It is linear in χ. Yet

    ∫ρ₀V_A = (√g/4√π) ∫ρ₀|_{F=0},  the same for every F                               (NUMERICAL, 8 digits)

in SWY's variables with Gaussian weight e^(−D²/g). The insertion Q(φ̄ ζ·Θ†σΘ)/g behaves the same way with twice the value. Here Θ are the four λ paired with the other four χ.

*Second method.* With the superspace code of `check_pairs.py`, ∫d⁶χ d⁸λ V_A at fixed D−F is one nonzero constant at four values of D−F, from size 1.9 down to 0.04. That is a flux through |χ|=∞.

**Errors, by section.**

* **§4c, proof:** "It is a surface term on R⁶ falling as R^(−4), up to a logarithm. It vanishes." FALSE with 1/g allowed. The homotopy is right and returns Ψ=φζ¹ζ²ζ³/g. Its flux tends to a constant. Counting powers of χ alone misses that λ grows as R^(3/2).
* **§4b, bullet:** the surface term "vanishes for n=1 and n=2". FALSE for the same reason. The title's "Exact support at D=F (stands)" also fails at first order: V_A adds a density spread over all D.
* **§4c and `check_pairs.py`:** the example φφ̄F·ζ/g does vanish, now also with D smeared. It is a safe case because it carries a factor F.

## 2. The corrected statement

**PROVED (short proof here, checked by the script on examples, not refereed).** Keep the Claim's symmetry, closure, weight and regularity hypotheses. Let g^(−p) be the most negative power of g in V.

* p≤0: ∫ρ₀V=0 for every F.
* p=1: the part of ∫ρ₀V that depends on F vanishes. A constant times √g may remain, or a logarithmically divergent constant if logs are present.
* p≥2: nothing follows. V=(F·F)²V_A/g² meets the Claim's hypotheses and moves the quartic response.

*Proof.* As in §4c, V=QΨ. Do the integral at fixed w≠0. There χ, D, K, L are Gaussian and λ, μ are Berezin, so there is no boundary in χ or D, and nothing special happens at D=F. The only boundary is |w|=ε→0. Large w is cut off by the quartic. Scale χ~ε⁻¹, λ~ε^(−3/2), μ~ε^(1/2), with D, F, g fixed. The flux of a term of Ψ with g^(−p) and n' factors of D or F is of order ε^(4+2n'−4p), up to logs, times a polynomial in ε²D and ε²F from the source term. For p≤0 it vanishes. For p=1 only n'=0 reaches order one. That term contains no F, and D is integrated over its own Gaussian. ∎

Consequences: R^(−4) is right only for p≤0. With p≤1 the growth bound on χ is not needed. c_half is safe because it is normalised by the leading quartic term. Normalising by the corrected F=0 integral would not be safe.

*Is p≤1 reasonable?* A disk has 1/g, and each w̄w pair adds one power of g in SWY's normalisation. So p≤1 is ordinary counting, but it is an input (CONJECTURE for the reduced string density). The bad p=1 terms are disks with only D(−1) boundary, where constant χ should decouple. If so, V_A never appears. I have not derived that.

## 3. The other targets

| Target | Result |
|---|---|
| SWY's complex at k=1, (x,θ) stripped | Correct. λ splits as Θ(4)+η+ζ(3), and μ as (w,μ)+(μ_K,K), where K covers SWY's K and L. PROVED (exact algebra) |
| QF=0, off-shell invariance | S=Q(…)+F·F with F as a constant added to E_R and E_C. QS=0 with K, K† and the D Gaussian. Integrating out gives (2.26). PROVED |
| D contour | Irrelevant at fixed w. Real and imaginary F agree with e^(−F·F/g). D must be integrated before w or together with it |
| {Q,K}=N | Holds on every generator, including (μ_K,K) and with Q²≠0. Gauge invariance is not needed for it. PROVED |
| Gauge quotient, φ=0 | Harmless. U(1) is compact, φ is neutral, and no step localises on φ |
| X₉–X₁₀ rotation, diagonal SU(2) | Symmetries of S and the measure. They act on Q and K as stated. PROVED for ρ₀. For V they are assumed. After §4b's change of variables V has only this subgroup, not all of SO(6)×SU(2)_R |
| V₀ | Pure terms are F^a g^m with a+2m=1, so a is odd and no scalar exists. PROVED |
| log χ², h log h | t→0 is safe, since tφφ̄+t²v² gives log t times at least one t. Tested with φφ̄ζ·W log χ². Coefficients of log separate and are closed |
| Smooth functions such as f(g(w̄w)²) | Harmless: t→0 lands on f(0) |
| 1/h terms | Not covered. The t integral can diverge. Excluded only by hypothesis |

**D smeared through D=F.** Five closed insertions of my own integrate to zero to 10⁻¹⁰ of their separate terms or better, for real, imaginary and zero F. Four contain w and μ, one contains K, one a logarithm. Three of them cancel at each w already, so the other two and the PROOF example (10⁻⁹) are the sharper tests. Dropping the fermion partners gives a nonzero answer. No contact term at D=F is left over. NUMERICAL.

## 4. Other attempts to break it

| V | Hypothesis that excludes it |
|---|---|
| V_A, and Q(φ̄ζ·Θ†σΘ)/g | **none** |
| (F·F)²V_A/g² | **none** |
| D·D/√g, closed, gives F·F/√g | integer powers of g |
| \|D\|, closed because QD=0, gives \|F\| | polynomial in D |
| √g (F·F)²/g² | integer powers of g |
| Q(φφ̄χ⁴F·ζ)/g² | growth in χ, or p≤1 |
| D368 toy vertex φφ̄F·F/g | closure |

QD=0 at instanton number one, so **every** function of D alone is closed. Supersymmetry and rotations never help there. Polynomial dependence on D does all the work.

## 5. Is §6 complete?

Not quite. It is honest about what it lists. These are used and missing:

1. **A lower bound on powers of g** (p≤1). Without it the argument fails.
2. **The symmetries of V.** The transverse rotation and diagonal SU(2) must hold for the string insertion, its regulator, Q_* and the change of variables. The Claim assumes this, but §6 does not name it.
3. **Regularity in D and in 1/χ².** I4 says "polynomial F". It must also say polynomial in D, with no inverse powers of χ² and no logs except log χ².
4. **I3 should be reworded.** The bound "no faster than χ²" is not enough, and with weight 2 and p≤1 it is not needed.

The physical inputs I1, I2, I4 and I5 were not tested here. c_half=0 is still conditional.

**What this leaves open.** Does the order-α′ insertion obey p≤1 after massless D3 and bulk modes are integrated out? Do the D(−1)-only disk terms of the form D χλλ/g and λ⁴/g vanish?
