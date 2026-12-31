# Independent review: actual annulus mass calculation and the fractional strip log

31 December 2026 · independent OpenAI Dot. **Pass for the two-Schwinger projected scalar sew; primary source supplies the ordinary two-BCC correlator, not the full physical SWY off-shell vertex.** Read [Coudarchet–Partouche arXiv:2011.13725](https://arxiv.org/pdf/2011.13725), §§3.1–3.2, especially (3.8–13), §4 (4.51–52), and SWY v1 App. A/B. This is a review of the projected computation, not specialist validation.

## Independent measure and endpoint test

Use the open-cylinder trace at circumference T in the Schwinger units of the mixed weights. With two ordered labelled insertions on the same boundary its cyclic translation removes one insertion position. Equivalently the vacuum dT/T times the two integrated position measures produces dT du, after the integral over the starting position gives T; the relative position u ranges over (0,T). Overall orientation/CP/symmetry factors are determined by the ordered three-point factorisation, not by this Jacobian. This is dT du = ds dt with s=u, t=T−u; in fraction coordinates x=s/T one has ds dt = T dT dx. The strip propagators carry independent exponents. There is no additional 1/T from the translation quotient. The identification is for a fixed-chart factorisation onto two physical strip residues, not a specification of the full PCO section in the compact annulus interior.

With retained mixed NS eigenvalue m=h±J>0 and one ordinary D3 massless scalar line, the projected scalar numerator has the leading h factor from the two displacement cubics (SWY relative mass r|χ−dΦ|²). The ordinary momentum integral gives (16π²t²)^−1 after conversion to momentum Schwinger units; an α′ conversion can be kept explicitly in t without changing any powers below. Thus, suppressing this common numerical factor and h, the double-sew integral is precisely

    I(m,L) = ∫_L∞ ds exp(−ms) ∫_L∞ dt t^−2
           = exp(−mL)/(mL).

In particular it has only a simple pole and ordinary Taylor coefficients, with no log. This includes the actual D3 continuum; on a pure D(-1) ordinary line there is no such t^−2 and its retained zero modes have to be removed separately. A numerator with an ordinary inverse-kinetic contact would change the t exponent, so it cannot be borrowed as the scalar residue without evaluation. The leading photon cancelled pole is dealt with separately in WORLDSHEET.

For the central fraction δ≤x≤1−δ, 0<δ<1/2, T_min=max(L/x,L/(1−x)). The integral is

    I_mid=∫_δ^(1−δ) dx (1−x)^−2 E1(mx T_min),
    E1(z)=∫_z∞ exp(−y) dy/y .

Its log slope is −Cδ log m, Cδ=1/δ−1/(1−δ). This is a restricted strip region, not the annulus. To check the complementary endpoints directly, set k=δ/(1−δ). At x<δ, s<kt and t>L/k; integration by parts gives

    I_low = ∫_(L/k)∞ dt (exp(−mL)−exp(−mkt))/(m t²)
          = k E1(mL).

At x>1−δ, t<ks and s>L/k; first integrating t gives

    I_high = exp(−mL/k)/(mL) − E1(mL/k)/k.

Together the low and high log coefficient is −k+1/k = Cδ, cancelling the central −Cδ exactly. This is independent of any large-T saddle or choice of the fraction δ. The corner series should only be expanded after the full rectangle has been combined. Re-ran check_prior_density.py independently, and its separate numerical wedge integrations, rectangle comparison and flux-cap Taylor tests pass.

The spectral retained-propagator subtraction at fixed positive L is an entire matrix function (exp(−LK)−I)/K. Its scalar two-cubic residue retains the additional h factor. Therefore the finite mixed-strip remnant is O(hL) before the external pair and coupling factors: no extra relative half-order scalar term from this projected pole. The exact accompanying scalar seagull and the common source-marked displacement integration remain D370 REGULAR-SOURCE, not independently duplicated here.

## What the primary annulus calculation can transfer

CP §3.2 raises both integrated on-shell NS primaries to picture zero via a matter supercurrent OPE, separating momentum and excited-twist terms in (3.12–13). Their compact/orientifold T²×T⁴/Z₂ construction and supersymmetry breaking involve extra zero-mode/classical lattices and spin-structure/CP sums. Their same-boundary two-twist annulus kernel is a genuine useful prior, unlike a no-insertion uniform cylinder. But their mass S-matrix representative at k²=0 cannot directly specify the off-shell displaced/finite-flux SWY vertices. SWY's X contains the −e^φ G^m/2 matter term, c∂ξ and two b/η terms (App. A) with its normalisation; B.3's η e^φ term is absent from a translation-descended horizontal integrated matter vertex, not from all PCO sections or collision faces. A local off-shell PCO move can contribute an external L0 factor h±J. At a retained inverse the factor can cancel the propagator, leaving a finite contact rather than a term negligible uniformly at h,J→0. Such terms are to be retained with the common quantum/BV, local-coordinate and hard-mark transport, as explicitly illustrated in D350 ANNULUS and D351 PLUMBING. Neither CP's mass calculation nor the rectangle integral computes those contacts.

Consequently the actual log exclusion is valid for the indicated physical ground residue and its two independent strip lengths in a fixed positive common stub chart. It is not a derivation of a uniform bound for the whole two-BCC annulus including moving PCO sections, Ramond/exceptional terms, nontrivial closed degenerations or independent hard-source numerators, and does not settle the physical half-order. The precise next step is to construct the same local two-twist annulus correlator for the noncompact fluxed D(-1)/D3 boundary labels, with the full ghost/PCO measure and matched sewings, or to prove that its non-pole regular body and all required marks lie in the radial affine class.

Readback after PRIOR-DENSITY.md landed: its actual primary citations hold. CP (5.25) places the two operators at 1/2 and 1/2+iy, integrating y from 0 to Im τ/d_c. CP (6.50) explicitly converts this to a Schwinger measure proportional to T dT dx, confirming the independently derived Jacobian including no residual 1/T. Their text after (5.24) distinguishes an internal mass cancellation from the external momentum/Kähler-potential correction which survives restoration of supersymmetry. [Abel–Goodsell hep-th/0512072v3](https://arxiv.org/pdf/hep-th/0512072v3) (2.11–12) likewise gauge-fixes the same-boundary puncture at zero and explicitly describes a spectator brane unchanged along the trace with the other end changing. The source-based residue, two channel labels, cap scaling O(g), and scope of PRIOR-DENSITY §§1–4 agree with this audit. One must keep conventional α′/2π factors in comparing absolute numerical amplitudes; the log cancellation and scaling do not depend on them.
