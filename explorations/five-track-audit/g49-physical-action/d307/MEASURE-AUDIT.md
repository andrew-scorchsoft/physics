# G49 D307: independent hostile measure audit (31 December 2026)

## Verdict
PASS as a derivation **within the prescribed SWY/Sen normalization and corrected real-cycle action**, with a distinct global integration class qualification. I reconstructed the powers directly from primary SWY v1 and Sen rather than reading the PR156 code first; then compared code/measure/t6_constants.py. No factor-of-k loophole or local phase mismatch found. This is not a derivation of physical worldsheet couplings, a proof of the entire OSFT integration class, a calculation of all higher string-coupling corrections, or specialist review.

## Primary sources
- SWY arXiv:2602.21281v1 https://arxiv.org/html/2602.21281v1 §§2–4, especially (2.2), (2.6),(2.9)–(2.13), (2.17)–(2.18), (4.2)–(4.8), (4.12)–(4.24).
- Sen https://arxiv.org/html/2104.11109 §4.4 (4.30)–(4.32), §5.
- Sen https://arxiv.org/html/2104.15110 (2)–(10), (22)–(24).

## 1. Independent measure calculation
Let N=k², C=π³τ₂, V_k=Vol(SU(k)/Z_k). Work in SWY generator normalization Tr(T^aT^b)=δ^{ab}, T^0=I/√k. Every adjoint mode has N real algebra components for each real target index. The mixed modes have 4k bosons and 8k odd variables.

Start from the (4.4) normalization before the gauge quotient, 2^(-12N) π^(-9N/2) C^(-7N/2). This also follows from (4.2)'s 2^(-8N) C^(-4N) (2π)^(-5N) multiplied by C^N and (2√(π/C))^N, using the positive auxiliary Gaussian convention following (2.9) and Sen (4.31)–(4.32).
 
The denominator (4.5) is (-4i)^N Vol U(k). In Sen (6)–(7), the angle accompanying I/√k has period 2π√k, and the remaining factor is the quotient by Z_k. Therefore Vol U(k)=2π√k V_k; using Sen (24) gives (2π)^[k(k+1)/2]/∏_(j=1)^(k-1) j!, in the stated near-identity Haar normalization. k=1 yields 2π, k=2 gives 8π³. The fundamental stretched string or spectator distinguishes the centre, so it is not appropriate to quotient U(k) itself by an extra k. If instead using period 2π/√k, the complementary SU(k) range must be the whole group; the product is the same. There is no independent 1/k! to add to the full matrix measure because the gauge quotient already handles the Weyl copies (the factor occurs in diagonal-gauge cluster decomposition, not independently).

Multiply the following Jacobians from SWY (4.8),(4.12),(2.11), choosing the stated real coordinates. Relative a and θ are traceless, while all six χ and eight λ per generator remain integrated.

| factor | 2 power | π power | C power | k power |
|---|---:|---:|---:|---:|
| (4.4) | -12N | -9N/2 | -7N/2 | 0 |
| gauge reciprocal | -2N-1 | -1 | 0 | -1/2 |
| mixed annulus | -6k | -2k | 0 | 0 |
| χ: tildeX=2√2 χ | 9N | 0 | 0 | 0 |
| relative a: tildeX=√(2/C) a | 2N-2 | 0 | -2N+2 | 0 |
| relative θ: inverse Berezin Jacobian | 0 | 0 | 4N-4 | 0 |
| xCM: tildeX^0=√k √(2/α') xCM/π | 2 | -4 | 0 | +2 |
| θCM: tildeθ^0=√k θCM/(2πi) | 8 | 8 | 0 | -4 |

The xCM carries α'^(-2). The i^8 in the Berezin Jacobian for θCM equals 1. The measure phase is addressed below. Total exponent of 2 = -3N-6k+7; exponent of π before converting C = -9N/2-2k+3; C exponent=-3N/2-2. The conversion C=π³τ₂ gives π^(-9N-2k-3). The only net explicit power of k is k^(2-4-1/2)=k^(-5/2). Thus
```
dμ_k corrected = i k^(-5/2)exp(2πikτ)
  2^(-3k²-6k+7) π^(-9k²-2k-3)
  τ₂^(-3k²/2-2) α'^(-2)/V_k
  × d^4x_CM d^8θ_CM dM_k exp(-S)
```
This is exactly (4.14) except for k^(-5/2) replacing k^(-7/2). Sen's bulk measure splits 10 bosonic and 16 fermionic coordinates; that yields k^(5-8-1/2)=k^(-7/2), and is not the D3 field count. Whether this is how the slip arose is conjecture. The arithmetic is direct. SWY (4.16) explicitly uses physical xCM and θCM and traces mixed fundamentals, so one cannot compensate by importing Sen's bulk graviton-trace/Goldstino insertions (10); the same mixed photon vertex appears as k=1 with a trace. Higher-order corrections to the collective-coordinate map are outside this leading calculation.

## 2. Orientation and auxiliary Gaussians
The gauge reciprocal phase from SWY (4.5) is i^N; the prescribed relative time Wick factor after (4.14) is (-i)^(N-1). Multiplying gives i for every k, with no alternating factor. This uses the convention of the preceding Gaussian and gauge denominator together. Sen 2104.11109 (4.31)–(4.32) integrates a real auxiliary φ¹ Gaussian yielding +2√π, with a single overall i in (4.30). SWY (2.6),(2.13) writes ξ¹ with wrong-sign Gaussian, evaluated using an implicitly normalized rotated measure; matching (4.4) fixes the positive modulus convention. Counting an additional i for this Gaussian independently of the gauge parameter/coordinate convention would double count. The local total i is not an independent physical contour derivation.

From SWY (4.10)–(4.11), isolate the D term with real M=W+iη[a,a], S_D=-2C Tr D² +(1/√2)Tr(D M). For one component the normalized imaginary-axis integral (D=iy) is √(2C/π)∫dy exp[-2Cy²-i yM/√2]=exp[-M²/(16C)]. Equivalently the D measure divides by its free Gaussian including the Jacobian i. Across 3N modes a raw i^(3N) is spurious and not an orientation of physical modes. It cannot be absorbed into one axion shift for every k; ratio exp(i3πk²/2) has non-factorizing parity. The auxiliary H of Appendix C likewise needs its normalization to cancel; its introduction must leave the original integral unchanged.

With the explicit product order in these equations, transposing an r×s rectangular grid of Grassmann labels contributes sign (-1)^[r(r-1)s(s-1)/4]; r=4,8,16 gives even r(r-1)/2, hence no sign. Pairing 4k μ with 4k μ̄ contributes (-1)^[(4k)(4k-1)/2]=1. Ghost pairing sign (-1)^[N(N-1)/2] is +1 since squares satisfy N mod4 ∈ {0,1}. Reordering even translation/other spin blocks also has no sign. A per-generator fixed sign s gives s^N=s^k for s=±1. These facts establish absence of an extra sign from these explicit reorderings, not a derivation of globally prescribed physical Berezin orientation.

## 3. Insertion moments and coefficient
Set T^c=Tr W^c and let M^c=W^c+iη[a,a], Tr M=T. In corrected H1, S has (1/(16C))Σ Tr (M^c)^2 and no independent U(1) double trace. To insert real source J in (4.18) complete the square:
```
  (1/16C)Tr M²+(i/√2) J Tr M
    =(1/16C)Tr(M+4√2 i C J I_k)²+2kCJ².
```
The shift is complex FI, not merely a real FI shift. PR155 proves compact-uniform holomorphic continuation for the *bilinear* moment-square polynomial (not complex modulus), and the Ward identity gives FI independence within H1 and real-cycle measure. On that proof, characteristic function = exp(-2kC J·J) Z(0), not positive exponent in SWY (4.19). This sign slip is harmless for fourth derivative at 0. Its fourth moment is (8kC)^2 times the three delta pairings; variance 8kC for each T^c. No hidden additional k factor in the photon insertions.

Use B_k=2^(3k²+6k-3)π^(9k²/2+2k-1)C^(3k²/2). SWY (4.21) with corrected k measure gains one explicit k, therefore after removing charge exponential its prefactor is k^(-1/2) rather than k^(-3/2). Multiplying corrected B_k √k V_k σ_-1(k) from Theorem B cancels powers and denominator, leaving exactly 4π⁴α'^4 τ₂^-2 σ_-1(k) times common kinematic tensor. At k=1 the same coefficient reduces to (3.16), independently checked in (3.9)–(3.15). The normalized k=1 reduced integral also checks: d^4w in footnote 5 is 4 times ordinary real measure, radial Hopf variables d^3W give π/W_0 times d^3W; integrating χ and the odd determinant yields 4π⁵∫_0∞ W_0² exp(-W_0²/(16C))dW_0=2⁶π^(11/2)C^(3/2)=B_1. This uses corrected local phase convention matching the one-instanton measure. Pr156's code correctly multiplies determinants, but its insertion factor is assumed input with FI independence, not separately tested by the symbolic code. The physical all-k conclusion remains conditional on proof and measure.

## 4. Contour and multiplier boundary
Sen 2104.11109 §5 explicitly distinguishes local thimble integral from global multiplicity and gives a real tachyon-soliton argument for unity. 2104.15110 (3) then drops ζ by invoking that argument; SWY follows the same prescription. Internal correction to SWY's *given* real cycle is consequently unambiguous, but the general charge-k coupled D3 OSFT pushforward onto these zero modes has not been demonstrated here. One cannot remove a sector-dependent ζ_k or additional thimbles by this Jacobian calculation. Provided ζ_k=ζ_1^k, |ζ_1|=1, and no other cycles, a consistent common shift of τ₁ can absorb ζ_1=exp(iφ) via τ₁→τ₁+φ/(2π); it is a convention only if used across every observable. At fixed physical axion this is a changed phase prediction. A modulus or arbitrary k-dependent multiplier is not absorbable. Intersection numbers normally are integers, possibly half under boundary contour conventions; not intrinsically an arbitrary unit phase.

SWY's h in (2.2),(2.16) is introduced from small Euclidean *separation*, species-specific to stretched string off-diagonal modes; exact same-end modes remain massless. After h→0 the Siegel gauge FP determinant vanishes, and the authors replace it using the gauge-invariant prescription (2.9). Adding a uniform positive Gaussian hQ to every centered variable is a good mathematical regulator but not automatically this physical separation-regulated OSFT contour. Noncompact asymptotic/Stokes issues and gauge boundary can be missed if equating the two. No finite poles is not proof of cycle homology.

## 5. Code cross-check and falsification
After deriving the factors independently from the primary equations, inspected PR156 code/measure/t6_constants.py. It uses precisely these Jacobians and the same field counts, tests k through 6 (my algebra proves the power identity for symbolic k) and assumes FI-independent insertion factor k². Code includes local permutation parity checks, but no independent global orientation/thimble calculation. No script executed in this audit; the equations above were derived manually. A different field split or physical collective-coordinate map, D3 external trace insertion, non-compensated complex auxiliary measure, extra U(1) action term, or different cycle changing FI independence would invalidate a step and must be explicitly justified. Within the paper's displayed definitions there is no such compensation for k^-7/2. State strongest conditional claim rather than “proves S-duality”; share with authors only as part of one cohesive technical note. No external contact or repository write.

