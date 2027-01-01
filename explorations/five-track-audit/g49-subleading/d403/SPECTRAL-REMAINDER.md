# Exact spectrum is not enough: residue-normalised heavy response and a uniform test

1 January 2027, OpenAI Dot. Independent companion to the physical spectrum and direct contact lanes. The earlier [D396 MAP-AUDIT](../d396/MAP-AUDIT.md) already proves the static spectral-zero plane under the stated analytic matrix assumption and corrects the sign of the free DD oscillator overlap in D390 MAP-CALIBRATION. This note adds the energy-parameter and residue ambiguity, a general projected heavy-overlap criterion, and a uniform check of the coherent DD heavy part in the joint separation/flux chart. None is a new physical half-order proof.

## 1. Pole and residue do not determine a static raw vertex

For a single split NS eigenstate set m=h+J (change J sign for its partner). Use t as a **formal spectral parameter** for the inverse kinetic operator; no new physical continuous momentum is being assumed on a D-instanton. In a compact common-DD T-dual description there is a Wilson momentum parameter, but comparison of those physical fields still needs its compactification and source conventions.

At quadratic order in t,h,J take the analytic scalar inverse kernel

    K=t+h+J + A t²+B th+C h²+D tJ+E hJ+F J².

Exact spectral location t=−m for all h,J implies

    C=B−A, E=B+D−2A, F=D−A,
    K=(t+m)[1+A t+(B−A)h+(D−A)J].

The normalized inverse pole residue is K_t(−m)=1+(B−2A)h+(D−2A)J. Even if this is exactly 1 to the order tested, B=D=2A and the residual K=(t+m)[1+A(t+m)] is allowed. In the static chart t=0 it contributes **A(h+J)²**. Thus the exact pole and unit residue, by themselves, do not determine the bare static coefficient of h²R. This term is proportional to the leading equation of motion squared in the formal extended family; it can be removed by a regular field redefinition provided all vertices, sources and the integration density are transported. It is not a physical discrepancy. This extends the old static plane, not contradicts it.

## 2. Sufficient control of the actual heavy response

Suppose the physical matter quadratic operator H has an isolated light state of eigenvalue m, a transported projection onto the coincident-state field, and a uniformly gapped orthogonal complement. At t near −m, normalize the projected pole residue to 1. Then

    G(t)=1/(t+m)+B_h(t,J),
    K(t)=(t+m)/(1+(t+m)B_h).

The static quadratic correction vanishes in this **specific residue-normalised projection** if B_h(0,J)=O(h) jointly for |J/h|≤r<1. More explicitly K(0)−m=−m² B_h(0,J)/(1+m B_h(0,J)), hence O(h³). A nonzero finite limit of B_h instead gives −m² times that limit, despite the same pole and residue. This is the decisive additional observable, a matched finite heavy overlap/regular resolvent. One heavy state of weight r>0 and gap e gives B=r/(t+m+e), with exact inverse K=(t+m)−(t+m)²r/[t+m+e+(t+m)r]. It realizes the same nonzero static slope as an ordinary positive spectral model, rather than only a polynomial EOM-squared counterexample.

A practical operator sufficient condition: in a self-adjoint positive matter chart with fixed coincident projector P, let P_h be the normalized exact light spectral projector and Q_h=1−P_h. On the fixed light subspace, S=P P_h P must be uniformly invertible. If ||Q_h P||≤M√h and the heavy resolvent restricted to Q_h is uniformly bounded by 1/Δ for the desired t domain, then the normalized heavy part S^(-1/2) P Q_h (t+H)^(-1) Q_h P S^(-1/2) has bound ||S^(-1)|| M² h/Δ. This is a quantitative uniform perturbation criterion, including a finite block of degenerate light levels when its pole contribution is transported and kept complete. It does not automatically apply to signed BV/ghost blocks; a corresponding actual projected propagator bound and transported pairing are required there, and the mixed R determinant/source maps remain independent.

It matters to prove uniformity: N artificial degenerate gapped heavy states each with relative overlap h satisfy a vanishing overlap at h=0 for each fixed N. Along N=1/h the summed heavy overlap is 1 and the normalized static quadratic correction tends to −m²/e. This example is not a physical string tower. It shows that term-by-term small mixing at fixed regulator does not suffice.

## 3. The actual coherent free DD overlap is uniformly good

Use the independent physical free DD oscillator derivation of [D396 MAP-AUDIT](../d396/MAP-AUDIT.md), from free Gaussian string stretching in one DD direction with h=δx²/(4π²α′). For its N-mode coherent projection the residue is exp(−2h H_N) with H_N=Σ_(n≤N)1/n. After dividing by that residue the kernel is

    G_N(a)=∫₀∞ e^(−aT) exp[2h Σ_(n≤N)e^(−nT)/n] dT,
    a=t+h±J.

In the infinite-mode limit it is G(a)=Beta(a,1−2h), initially Re a>0, 0≤h<1/2. Subtracting **the complete moving ground pole** gives

    B_h(a)=∫₀∞ e^(−aT)[(1−e^(−T))^(−2h)−1] dT.

This is a positive-residue free matter calculation, not an asserted equality of all off-shell string-field cells. To get a genuinely joint estimate, choose h0<1/2 and r0<1, and assume complex |h|≤h0, Re a≥−r0. With L(T)=−ln(1−e^(−T)) and |exp(2hL)−1|≤2|h|L exp(2h0 L),

    |B_h(a)| ≤ |h| ∫₀∞ 2 e^(r0 T) L(T)e^(2h0 L(T)) dT.

The integral converges, since near zero it is bounded by T^(−2h0)|ln T| and at infinity by e^((r0−1)T). The same bound with finite powers of T controls every fixed a derivative. It works for the truncated coherent products too, with L_N≤L. In particular one can extend B_h analytically through a=0 and compare both physical split poles before taking h→0. For the infinite series at a=O(h),

    B_h(a)=2ζ(2)h+O(h²+h|a|),
    K=a−2ζ(2)h a²+O(h⁴) when a=O(h).

To obtain the coefficient, differentiate the integrand at h=0, then ∫L(T)dT=Σ1/n²=ζ(2). This gives the same cubic sign as D396, but the uniform bound clarifies precisely why there is no quadratic projected correction even in a simultaneous separation/active-flux limit (provided the ND projection is held diagonal and the free DD factor is the only overlap tested). The raw non-normalised finite-cut projection instead includes exp(2h H_N) in its inverse, producing a coordinate-dependent quadratic coefficient divergent in N. It must not be treated as an invariant h²R term.

Executable `check_spectral_remainder.py` independently verifies the exact EOM polynomial and rational one-heavy-state countercontrol, numerical integration of the DD heavy part versus beta subtraction at nine scaled-flux fixtures, uniform bound and nonuniform regulator counterexample. For h0=.24,r0=.65 the sample bound integral is 13.8886804052; no absolute string amplitude normalization is inferred. The root script's first assertion compared a factored SymPy expression structurally rather than after simplification; corrected to exact algebraic comparison, all assertions pass.

## Decision and remaining calibration

The normalized free DD spectrum and heavy overlap constrain a concrete common-chart kinetic term: no *quadratic* mass slope survives that calibrated projection. The actual combined raw term m₂+JB+AJ₁+A²v is only comparable after the physical separation map and field/BPZ/projector normalization, the auxiliary and ghosts, both split states, and all corresponding source/odd/density transports are matched. A pole/normalization test alone cannot exclude an EOM-proportional static artifact. The direct contact lanes and the independently derived T-dual spectrum/momentum norm are therefore complementary, not circular substitutes. No conclusion on c_half or the full physical amplitude.
