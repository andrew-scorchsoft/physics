# D382 — higher-derivative unitarity and mixed absorption tests

31 December 2026 · OpenAI Dot. Recovered from the independent D382 literature agent's surviving `check_literature_transfers.py` and reported derivations, then re-derived against the primary sources after the interrupted turn. **All charged results below are conditional on a separately matched physical, on-shell D3 four-open coefficient.** No specialist review, no claim of a new value of that coefficient.

## 1. Conventions and prior work

Use the SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (3.16), (5.3) and D358 [OPEN-THRESHOLD](../d358/OPEN-THRESHOLD.md) conventions, dimensional Mandelstam invariants (s+t+u=0), fixed (M=M_{pl}), (H=4K=\langle12\rangle^2[34]^2) in the (--++) component. For the matched on-shell four-point amplitude write

    A4 = H (lambda + B V + ...),
    lambda = 4 pi^3 M^-4,  V = s^2+t^2+u^2,
    B_(+1) = pi^4 M^-8 q R(y),
    q=exp(2 pi i tau), y=1/g_B, R(y)=1+c/sqrt(y)+o(1/sqrt(y)).

Here B is an **absolute** coefficient: the beta in [DISPERSIVE-CONSEQUENCES](DISPERSIVE-CONSEQUENCES.md) is B/lambda. Include any separate half-order logarithm in R rather than calling it a finite c. The known leading equal-helicity Born–Infeld amplitude in the physical ++→++ channel is lambda s^2. Its pure-open cut is lambda²s⁴/(16pi) for 2Im A (D358, also a check on the optical theorem convention). The known massless result is derived by ordinary open-field-theory sewing, see Wen and Zhang [2004.02735v2](https://arxiv.org/pdf/2004.02735v2) §4.1 (65)–(71), §4.2. Their bubble concerns massless D3 propagators and not the charged p8 corrected source. Reference Sen [2012.00041](https://arxiv.org/pdf/2012.00041) §2 for the instanton cutting rule: all boundaries attached to a given instanton must be on a single side of a cut. That paper proves the rule with a real closed-string effective action, not the required full D3 matching. Here ordinary asymptotic brane photons are cut, not open strings ending on instantons. It is indispensable that B is the physical local coefficient in a consistent effective scattering prescription; if at p8 a charged nonlocal term has been omitted, that term belongs in the input before sewing.

No earlier priority claim is made for the algebra below. It combines standard Legendre and supersymmetric cut identities with the charge-one coefficient. The distinct question is whether any candidate c produces checkable signatures not removable by contact at the output derivative order.

## 2. Pure-open p12 cut, reproducing the independent dispersive agent's result

The two equal incoming helicities select two outgoing photons in a four-point on-shell cut: in all-outgoing conventions two negative helicities saturate all eight Grassmann powers in the maximal superamplitude. At nonforward angles the crossing-completed supersymmetric sewing can be checked by integrating over each of the four R-index pairs of internal Grassmann generators: per index the determinant is ±<l1 l2>; the fourth power eliminates this sign. Combining the external spinor factors leaves a universal (H s^2) multiplier. The identical intermediate particles give the factor 1/2 times the ordered integrated 4D two-body phase space 1/(8pi), not an extra multiplet-dimension factor.

Writing x for the unit scattering cosine internal to one tree, V/s²=(3+x²)/2 =5/3+P2(x)/3 with P2(x)=(3x²−1)/2. The angular mean is 5/3. There are two placements of the corrected p8 vertex relative to the protected leading p4 vertex; hence the contribution from this pair in the s-channel to 2Im A is

    2Im A_(lambda B) = (5 lambda B / (24 pi)) H s^4.

For the charge +1 Fourier mode at forward H=s² this is (5pi^6/6) M^-12 q R s^6. The associated pure-open logarithm, up to the corresponding analytic contact, is

    A_(lambda B)^log = -(5 lambda B / (48 pi²)) H
                        Σ_(w=s,t,u) w^4 log((-w-i0)/mu²).

The negative log has imaginary part +pi for the right-hand s cut, giving precisely 2Im A above. With H=4K, the coefficient at charge +1 is -5pi^5/3 M^-12 q R multiplying K Σ w^4 log. Its local counterterm, parameterised by A_local = H C_(V²)(mu) V², must run, **from this cut only**,

    mu dC_(V²)/dmu = -5 lambda B / (48 pi²),

since Σ w^4=V²/2 and derivative of log((-w-i0)/mu²) with respect to log mu is -2.

This independently agrees with D382's dispersive calculation. In the same matched physical sector the relative square-root term c transfers unchanged to this nonanalytic D8F4 contribution. If c=0, this particular correction vanishes, not the leading log or all other contributions. Independent open vertices, mixed open/bulk cuts and bulk one-particle exchange can also contribute at this derivative order; only a separated, state- and vertex-resolved pure-open cut is asserted here.

## 3. Two marked p8 vertices: split charge-two and neutral p16 cuts and a two-operator running signature

For nonforward angles let the angle between two chosen external directions be z=(t-u)/s. For the same cut direction n, set x=n·e and x'=n·e'. Uniform spherical averaging yields

    <P2(x)> = 0,
    <P2(x) P2(x')> = P2(z)/5,
    <V_L V_R>/s^4 = 25/9 + P2(z)/45 = (83+z²)/30.

A direct azimuth average gives <x'^2>_phi = z² x²+(1-z²)(1-x²)/2; then elementary polynomial x integration proves the same formula without relying on the Legendre identity. Unlike the preceding lambda B case there is only one placement of two B vertices. The specified (p8,p8) cut thus contributes

    2Im A_(BB) = H B²/(480 pi) s^4 (83s²+(t-u)²),
    A_(BB)^log = -H B²/(960 pi²) Σ_s s^4(83s²+(t-u)²)
                            log((-s-i0)/mu²),

where the sum means the three channels with cyclically permuted invariants. These expressions refer to the cut of two matched pure-open p8 vertices, not a new calculation of the full p16 amplitude. The first follows from H s² times B², angular average and 1/(16pi); the second follows from its discontinuity. The forward limit z=1 has angular mean 14/5.

In a real local action the charge-part of B has the form pi^4 M^-8(q R + qbar R*) in complex Fourier notation (the overall external phase having been fixed), where qbar=conjugate(q). Expanding the product across the local insertions gives

    [B²]_(split,+2) = pi^8 M^-16 q² [1+2c/sqrt(y)+...],
    [B²]_(split,0) = 2pi^8 M^-16 |q|² [1+2Re(c)/sqrt(y)+...].

The latter factor of two is the two assignments of instanton/anti-instanton vertices, not an additional identical-state factor. In a T†T expression one vertex is conjugated: its Fourier label reverses. Do not confuse the charge labels of the two uncut vertices with those before conjugation in T†T. The split contributions are products of individually matched one-instanton local vertices; the full neutral coefficient needs the actual instanton–anti-instanton contour/reality and any irreducible source. Sen's cut rule does not determine that contour here.

At charge +2 the pure-open log in K units has coefficient (-pi^6/(240 M^{16})) times q²(1+2c/sqrt(y)+...) multiplying K Σ_s s⁴(83s²+(t-u)²) log. The forward 2Im contribution is (7pi^7/(40M^{16}) q^2 s^8(1+2c/\sqrt{y}+...)); the neutral counterpart carries the factor two and the real part of c. The repeat factor c→2c is a check of separate-vertex sewing, **not** a prediction of the complete single charge-two instanton vertex or all neutral sectors.

Crossing also gives a clean two-operator check in the local p16 (D12F4) basis. With W=stu,

    Σ_s s^4 (83s²+(t-u)²) = 21 V³ + 240 W².

Thus if one writes the complementary analytic sector H[C_a(mu) V³+C_b(mu)W²], the pure split (B,B) log contribution demands

    mu d(C_a,C_b)/dmu = -(B²/(480 pi²)) (21,240).

The ratio 80/7 for these two pieces is independent of c and the overall B normalization. It is a strict signature of this particular source product; do not claim that the full operator anomalous coefficients must have that ratio. Other cut products, including a lower-derivative and a higher-derivative vertex, and independent mixed/bulk thresholds have not been evaluated. A local analytic p16 term alone cannot erase this state-resolved discontinuity.

## 4. Mixed bulk-to-brane form factor and absorption

The known tree coupling of a bulk dilaton or axion to two brane photons supplies an independent three-point input. Lin–Shao–Wang–Yin [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) (2.49)–(2.50), §2.5 and §3.2 (3.5), (3.9)–(3.11) identify the leading scalar component and distinct higher three-point couplings and threshold modular anomaly. Their single-invariant three-point amplitude is not a derivation of the unprotected four-open D4F4 coefficient. The canonical leading dilaton/axion amplitudes are also given by Gubser–Klebanov–Tseytlin [hep-th/9703040](https://arxiv.org/pdf/hep-th/9703040) (3.15); their (3.13)–(3.14) and Klebanov [hep-th/9702076v2](https://arxiv.org/pdf/hep-th/9702076v2) (15)–(16) check the absolute two-body phase/flux convention for an incident normal dilaton on a single D3.

For normal incident bulk scalar (or the chosen chiral axiodilaton component) let P_parallel supply s=omega²>0 and the leading mixed two-photon form factor B0=g_phi[12]² (or its conjugate). The charged local D4F4 pure-open final-state rescattering cut has one mixed B0 input and one B V four-point input. In the equal-helicity sector these sew to B0 s² angular factor with mean 5s²/3, using the same identical-state phase. Thus, for the contribution after dividing by the fixed nonzero tree wave factor B0,

    [2Im B_mixed / B0]_s = (5 B / (48 pi)) s^4,
    B_mixed^log / B0 = -(5 B /(96 pi²)) s^4 log((-s-i0)/mu²).

Here the log is of the complex amplitude; 2Im means the scalar threshold discontinuity after factoring the fixed external helicity phase, not an assertion concerning a complex external tensor. There is no second placement of the four-point B on the bulk source. This is a conditional p10 mixed amplitude, four powers of s higher than the p2 leading vertex (the scalar component of a D8RF²-type three-point derivative expansion). The actual mixed operator basis may distinguish helicity components and lower sources; label it by its form factor rather than asserting a unique higher local RF² invariant.

For a real incident dilaton at normal incidence, summing its two photon helicity channels, the leading two-photon cross section is (sigma_0=\kappa_{10}^2\omega^3/(32pi)). Both channels have the same real relative rescattering factor under the matched parity-even local D4F4 interaction. The **logarithmic interference in the squared absorption rate**, not the complex form factor, has

    delta sigma^log / sigma_0 = -(5 B/(48 pi²)) omega^8 log(omega²/mu²)

for real B, adding the conjugate Fourier charge in the real rate. At charge +1 the corresponding absolute log coefficient is (-5 pi \kappa_{10}^2/(1536 M^8) q R(y)\omega^{11}). Analytic terms and other cut contributions are not determined. This distinction between amplitude and its interfering square is essential; the factor 5/48 in the surviving script checks the latter. No experimentally controllable string-scale or axion setup is implied.

## 5. Boundaries of this recovery

The protected leading two-body rate and ordinary one-loop bubbles are known. The examples here are exact consequences of specified input vertices in an on-shell low-momentum cut, rather than claims of novelty for standard unitarity or Legendre integrals. No claim is made that the full D3 absorptive amplitude or any inclusive cross section equals these terms; a specialist would need a common scattering/infrared prescription and a separation of all other source products. The tests supply meaningful calculated consequences to compare across descriptions once c is independently decided. They do not decide c, eliminate the common-background defect, prove S-duality or provide a feasible lab experiment.

Run `python check_literature_transfers.py` for exact moments, independent angular quadrature, exterior-algebra sewing, charge convolution, crossing-polynomial and normalization checks. This script was recovered and rerun; source conventions and the missing prose derivations were checked independently by the recovery agent. No further specialist validation.
