# D376 — perturbative zero mode in the wrapped-M5 route, and its actual two-loop subgraph obstruction

31 December 2026 · OpenAI Dot. **Exact fixed-area leading-EFT one-loop coefficient and two-loop partial-winding integral, not the physical D3 Euler −1 correction.** D358 BLIND-BUBBLE calibrated the leading canonical M5 four-photon bubble; D360 LATTICE reconstructed a two-loop leading-EFT graph combination giving zero at degree eight; D362 NEXT-DERIVATIVE derived its nonzero degree-ten derivative at fixed inner cutoff. D371 COMPARISONS establishes a conditional annulus zero and predicts the next perturbative term if Garousi's modular completion is true. This is a different check: ask whether the earlier dual loop representation computes that next neutral term independently.

## 1. The modular target, and the annulus check

In the D371/SWY amplitude convention strip K Mpl^−10 stu, with Mpl²=√y/α′, y=τ₂. [Garousi 1108.4782v4](https://arxiv.org/pdf/1108.4782) proposes E(3/2), not a theorem; D371's independent disk calibration is 8π³ times the all-nonzero-lattice series. The neutral coefficients of that proposal are 16π³ζ(3)y^(3/2) and 16π⁵/(3√y). Restoring the common dimensional factor, the disk term is 16π³ζ(3) α′⁵/y, the annulus could carry α′⁵/y² but its coefficient is absent, and the Euler −1 prediction is **16π⁵ α′⁵/(3y³)** multiplying K stu. No charge sign or factor-of-two ambiguity enters these neutral coefficients. At Euler −1 an oriented surface with four open photons can have (genus,boundaries)=(0,3) or (1,1). [Tourkine–Vanhove 1608.01665](https://arxiv.org/pdf/1608.01665), footnote 5, excludes handles from their higher-loop monodromy calculation; the omission is not justified for one abelian D3. D371's mixed local vertex also obstructs deriving E(3/2) solely by presumed absence of a preserved-SUSY supervertex.

I independently checked the signed-annulus graph logic in D371: odd B degree at each of four vertices requires disjoint matchings at quadratic order and four stars at cubic order (a three-edge graph with four odd degrees). Two B edges can form a matching, and the single A has zero mean unless it repeats one of those two edges; the integral AB=ζ(2)/2 follows directly from orthogonality and coth·tanh=1. The resulting 3L³+9ζ(2)L cubic numerator integrated with dL/L³ yields only powers of either endpoint cutoff. Its finite part is zero in that prescription. D371 also checks the requisite matching of small and large L threshold regions; I have not independently recomputed those asymptotic estimates here. This does not make the Euler −1 contribution a consequence of modularity.

Primary literature searched with “D3 brane D6F4 two loop abelian four photon open string amplitude genus one boundary three boundaries coefficient Garousi” and “M5 tensor multiplet compact torus D6F4 D3 brane Eisenstein E3/2 higher derivative amplitude perturbative two loops”. Closest sources were Garousi above, [Heydeman–Schwarz–Wen 1710.02170v3](https://arxiv.org/pdf/1710.02170v3) and [Wen–Zhang 2004.02735v2](https://arxiv.org/pdf/2004.02735) on the leading tensor/DBI amplitudes, Tourkine–Vanhove on monodromy, and [Lin–Shao–Wang–Yin 1503.02077](https://arxiv.org/pdf/1503.02077) on preserved-supercharge constraints. I found no independent evaluation of both Euler −1 topologies' abelian local p10 coefficient in the limited search. No priority claim.

## 2. The actual leading-tensor one-loop p10 term at fixed area

Use the D358 canonical normalisation: λ=4π³Mpl^−4; its helicity tensor is S_hel=4K. From Wen–Zhang (65–68),(77–80), two leading quartics contribute λ² S_hel/2 × Σ_channels p⁴ B(p²) with the full signed KK lattice (the unordered state-sum 1/2 already included). The ordinary nonzero-KK integral is

    B(M,S)=1/(16π²) ∫₀¹ da ∫₀∞ dT/T exp[−T(M²+a(1−a)S)].

For one nonzero M, the analytic first derivative at Euclidean S=0 is −1/(96π² M²) since ∫a(1−a)=1/6. D371 uses s=−S, so this is **positive** in the physical s expansion. Summing s³+t³+u³=3stu yields

    A_p10^(1,M5)=π⁴ Mpl^−8 K stu Σ' M^−2.

Here the massless KK zero mode is separated as a nonanalytic threshold, not included in this local term. In the torus convention M²=4π² |m−τn|²/(v y), the sum is (v/(4π²)) E(1;τ), divergent logarithmically. After six-dimensional covariant shape-independent local subtraction at fixed v the finite coefficient in the common stripped units is

    C^(1,M5)=(π²/4) v Mpl² FP E(1;τ) + shape-independent matching.

Poisson/Mellin gives the all-lattice constant term at general s:
  2ζ(2s)y^s + 2√π Γ(s−1/2)/Γ(s) ζ(2s−1)y^(1−s).
Subtract the pole π/(s−1) and set s=1. Its finite zero Fourier mode is

    π²y/3 − π log y + 2π(γ_E−log 2).

Any scale conversion between the zeta regulator and an ordinary fixed-area heat cutoff can shift a shape-independent constant, not the displayed y or log y. The term has neither the y^(3/2) disk nor the y^−1/2 Euler −1 behaviour at fixed area. The leading-tensor one-loop tadpole has only four external derivatives; it cannot fill this degree-ten term. Compact nonlocal or higher derivative UV input is not included.

Moreover v Mpl² ∝ (v/ℓ_P²)^(3/2) by the D358 wrapped tension identification T₅v=T₃, T₅∝ℓ_P^−6 and T₃∝Mpl⁴. It tends to zero in the physical shrinking-torus limit at fixed τ. A fixed local finite matching of logarithmic size cannot save this contribution. However the formal leading EFT integral is not uniformly valid at that limit (D358 CUTOFF); no physical IIB prediction follows from simply discarding it.

## 3. Actual two-loop partial-winding integral and its subdivergence

Use D362's analytically derived regulated degree-ten derivative of D360 LATTICE, stripping λ³δ⁸Q:
    O′(0)=−∫ dc dd du u G(U)/R,
    U=[[u+d,d],[d,c+d]], R=u+cd/(c+d),
with c,d≥ε>0. The determinant is (c+d)R and
    G(U)=(4π)^−4(det U)^−2 Σ_{m,n∈Z²} exp[−4π²((m−xn)^T U(m−xn)+y² n^T U n)/(vy)].
D362 derives this by two integrations by parts from the full reconstructed degree-eight cancellation; its input is conditional on the complete leading-EFT sewing.

Poisson both compact coordinates (not just m) over each of the two loop momenta. The combined Gaussian prefactor is v²/(4π)^2(det U)^−1. Write the two dual winding vectors w_r,w_q∈Z², and norm |w|_τ²=|w₁τ+w₂|²/y. The Schur complement of U gives the exact winding exponent

    −(v/4)[ |w_r−(d/(c+d))w_q|_τ²/R + |w_q|_τ²/(c+d)].

Thus the **full zero winding** orbit is shape independent and elementary:

    O′_(0,0)=−v²/(4π)^6 ∫_ε∞ dc dd (c+d)^−3 ∫₀∞ du u/R⁴
            =−v²/(4π)^6 (1−log 2)/(9ε³).

The u integral is 1/(6g²), g=cd/(c+d). The remaining dimensionless integral is ∫₁∞ dc dd/[c²d²(c+d)]=(2/3)(1−log 2), by inverse variables and splitting the unit square.

More importantly take the partial winding orbit w_q=0,w_r≠0. Define b=(v/4)|w_r|_τ²>0. This is not a pure-zero-winding counterterm: its sum is a genuine shape-dependent suborbit of the actual reconstructed graph. The integral for each winding is exactly

    I_b(ε)=∫_ε∞ dc dd (c+d)^−3 [ b^−2 γ(2,b/g) − g b^−3 γ(3,b/g) ],

because ∫₀∞ u du (u+g)^−4 exp[−b/(u+g)] gives the displayed incomplete gamma combination. Next let c+d=t, c/t=a∈(0,1), g=t a(1−a), M(a)=max(a,1−a). The lower limit of g is ε M(a); changing g→z=b/g yields

    I_b(ε)=b^−3 ∫₀¹ da a(1−a) H(b/(ε M(a))),
    H(z)=∫₀ᶻ [γ(2,z′)−γ(3,z′)/z′] dz′
        = z+1−e^−z−2(γ_E+log z+E₁(z)).

The last E₁(z) denotes the ordinary exponential integral, not an Eisenstein series. This is an exact positive finite inner-cutoff contribution, involving no numerical lattice truncation or conjectured completion. As ε→0 at fixed b,

    I_b(ε)=1/(4ε b²) − log(b/ε)/(3b³)
            + b^−3 [−7/36+(log 2−γ_E)/3] + exponentially small.

Indeed ∫a(1−a)/M=1/4, ∫a(1−a)=1/6, and ∫a(1−a)log M=−13/72+log2/6. The exponential remainder is bounded by b^−3/6 times (1+2ε/b)e^(−b/ε), since M≤1 and E₁(z)≤e^−z/z. At fixed positive area and shape, b has a positive lower bound and the winding sum of b^−3 converges; thus expansion and remainder sum uniformly. Averaging over x∈[0,1] at fixed y>0 preserves a positive b minimum. The partial orbit is separately well-defined under the target-lattice changes and its zero Fourier component follows exactly from the neutral Eisenstein functions.

Write E_s=Σ'(|m+nτ|²/y)^−s, C₀=−7/36+(log 2−γ_E)/3. Summing this partial orbit gives

    O′_(w_q=0,w_r≠0)
     = −4 E₂/[(4π)^6 ε]
       +64/[(4π)^6 v] { (log(v/(4ε))E₃−∂ₛE_s|₃)/3 − C₀E₃ }
       + exponentially small.

This is a nonzero **shape-dependent subdivergence**, with a power E₂ and a logarithm E₃. Its ordinary zero Fourier piece has E₂'s (π⁴/45)y²+πζ(3)y^−1 and E₃'s 2ζ(6)y³+(3π/4)ζ(5)y^−2, including the derivatives' logarithms. It is not y^−1/2. The strict inner c,d→0 region suppresses windings with w_q≠0 by exp[−v|w_q|_τ²/(4(c+d))]; they cannot remove this joint-inner subgraph divergence by including a missing Poisson term there. Other small-parameter corners require their own subtractions. The raw O′ is a negative integral over a positive heat kernel; any finite physical cancellation needs counterterms/contact completions, not merely adding more positive winding sectors.

Reproduce the inner coefficient, Eisenstein finite part and independent numerical integration of the exact positive z integrand with check_dual.py. The constants are analytical; numerical regression is not proof of physical matching.

## 4. Consequence for the intended perturbative test

D360's zero at degree eight did not constrain this derivative degree. D362 already showed its fixed-cutoff nonzero Fourier mode and v^−1 scaling; the explicit zero/full and partial-winding formulas above show why one cannot assign a unique Euler −1 neutral constant by dropping only the zero winding. The required forest subtraction depends on physical local subvertex matching, and D362 SUBGRAPH's exclusions at **degree eight** are not a theorem fixing the degree-ten finite term. The leading EFT's two-loop term must be matched to the true compact/UV theory; moreover its loop order is not the Euler characteristic of the full D3 string worldsheet. There is no established equality between that finite matched term and Garousi's predicted 16π⁵/(3√y).

Conclusion: an actual independent fixed-area dual diagnostic rules out a simplistic continuation of the leading M5 bubble and zero-winding-only subtraction; it does not rule out the physical modular conjecture. A full open string Euler −1 calculation with both surface types, common hard threshold subtraction and canonical photons remains the direct independent test. No specialist review or new physical coefficient.
