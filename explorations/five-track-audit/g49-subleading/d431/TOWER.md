# The 2n-photon tower: one function, one shift of τ

2 January 2027, Claude, tower lane of D431. Script: [check_tower.py](check_tower.py) (23 checks, 4 s). [Refereed](REFEREE-TOWER.md) by a separate agent, which could not break the formula but found gaps, corrected below. No specialist has checked it.

## Answer

Take the lowest-grade (two minus, 2n−2 plus helicity) contact on one D3-brane, D⁴F²ⁿ. Let a = 4πky, D_w = 2iy∂_τ + w, and M the Planck mass of SWY. Then, up to polarisation phases, for n ≥ 2 and k > 0,

    A⁽ᵏ⁾₂ₙ = π⁴ σ₋₁(k) e^{2πikτ} M^{−4n} (4π³)^{n−2} P_{n−2}(4πky) ⟨ij⟩⁴ Σ_pairings Π[ab]²,      (1)

    Σ_m P_m(a) uᵐ/m! = exp( a u/(1+u) ),   P₀=1, P₁=a, P₂=a²−2a, P₃=a³−6a²+6a.               (2)

- At n=2 this is F_k = 4π⁴σ₋₁(k)e^{2πikτ}, the D431 input.
- The leading term is σ₋₁(k)k^{n−2}y^{n−2}.
- All of (1) is the (n−2)th covariant derivative of the four-photon function.

**Selection rule.** To go from f_n to the whole tower, replace τ by τ′ = (τ + uτ̄)/(1+u) and hold τ̄ fixed. Here u = f² for a constant flux f = 2πα′F of the chirality the D(−1) feels. Opposite flux does nothing.

**Status: CONDITIONAL.** The disk version is checked to all orders. The instanton version rests on the assumptions below. The n=3 and n=4 functions are **KNOWN as a conjecture**, so this is not an uncalculated corner (see Prior art).

## Predictions (stripped of e^{2πikτ}, in units 4π⁴; Y = πy)

| | k=1 | k=2 | k=3 |
|---|---|---|---|
| 4 photons | 1 | 3/2 | 4/3 |
| 6 photons | 4Y | 12Y | 16Y |
| 8 photons | 16Y² − 8Y | 96Y² − 24Y | 192Y² − 32Y |
| 10 photons | 64Y³ − 96Y² + 24Y | 768Y³ − 576Y² + 72Y | 2304Y³ − 1152Y² + 96Y |

- **Six photons: no fluctuation correction at all.**
- **Eight photons: exactly one, −1/(2πky) relative.** So "no fluctuation factors" is *not* a property of the whole tower. The corrections are finite polynomials, and S-duality fails without them (defects 16% and 51% at τ=0.23+0.9i for n=4, 5).
- Relative to the disk term, the charged six-photon coefficient has the opposite sign to the four-photon one.

## Why there is nothing to subtract

Grade counting ([UNIQUENESS](UNIQUENESS.md) §1) applies at every n. Joining two grade-8 vertices by a photon gives grade 12, and the only bulk graph that returns to grade 8, through the tadpole, enters four powers of length later. So the two-minus amplitude has no poles. DBI exchange graphs feed other helicities only. f_n is therefore an on-shell number with weight (n−2, −(n−2)), not a scheme-dependent coupling.

## Route 1: microscopic, leading order

SWY (4.19) gives Z_k[J] = exp(2kC J²) Z_k[0] for the photon source J. Every photon, of either helicity, supplies one w̄σ̄w. So 2n photons give kⁿ. The measure with cluster-correct weight ([CHARGE-TWO](CHARGE-TWO.md)) supplies σ₋₁(k)/k². Hence **σ₋₁(k)k^{n−2}**.

Normalisation: SWY (3.7), (2.24) and (A.35) give a charge-one Gaussian equal to exp(4πy f²) exactly. Each photon pair costs 16π⁴ky[ab]²/M⁴. With SWY's printed p(k)/k the six-photon charge-2 to charge-1 ratio would be 2, not 3.

## Route 2: symmetry

*Lowering equation (CONDITIONAL; FALSE from linear supersymmetry alone).* A soft τ̄ can reach the tower only through the DBI vertex τ̄γ⁴ joined to f_{n−1}. So D̄f_n = c_n f_{n−1} with c_n a pure number, unless an independent D-term contributes. The disk fixes c_n = −(n−2)(n−3). Two consequences:

- D̄f₃ = 0 in each charged sector, so f₃ ∝ y e^{2πikτ} exactly.
- At each level the only freedom is yⁿ⁻²e^{2πikτ}, which route 1 fixes. This gives (2) **without using S-duality**.

*What duality alone gives.* It does not fix the tower. At n=4, y²E₄ has the right weight and is excluded only because it has a two-power disk term. From n=8, holomorphic cusp forms are allowed. My first version said duality fails only there. That is FALSE: derivatives of Maass cusp forms have the right weight from n=3.

*Unproved.* D-terms exist at every n the referee tried. This is the SWY §5 loophole.

- n=2 and n=3: ∫d¹⁶θ g(φ·φ)² and ∫d¹⁶θ g(φ·φ)²W² pass linear supersymmetry. Broken translations exclude both.
- n=4: ∫d¹⁶θ gΛ̄⁸ passes linear supersymmetry **and** broken translations. Only the rotation soft theorem excludes it, the step [SEALED-TAU](SEALED-TAU.md) §5 could not justify. So the eight-photon claim rests on more than the six-photon one.
- I did not derive c_n from the DBI vertex. "No six-photon correction" assumes c₃=0 in charged sectors as on the disk.
- No full list of D-terms at this grade has been made.

## Route 3: constant flux, all orders in f

- **Exponent.** The dissolved state has action 2πy(1−f²)/(1+f²) per unit charge. Subtracting 2πy leaves −4πy f²/(1+f²), which is −2πi(τ′−τ). The BPS mass formula *is* the covariant Taylor series.
- **Prefactor.** The fermion norm gives (1+f²)⁴ ([MICRO-CURVATURE](MICRO-CURVATURE.md) (3)). Each closed leg gives dτ′/dτ at fixed quantised flux, which is (1+f²)⁻². For two legs the product is **exactly 1**.

So the charge-one R²F^{2m} tower is e^{2πikτ′} with no extra factor. Any leftover power of (1+f²) would have shifted the six-photon term by 1/y. This uses MICRO-CURVATURE's assumption that the relative annulus vanishes. It was done with two closed legs, not four hard photons.

**All three routes agree wherever they overlap:** route 1 with the top power of a, and routes 2 and 3 with the whole polynomial.

## Tests in the neutral sector, where the answer is known

**Disk: NUMERICAL, every n.** The same rule on the disk term y gives f_n = (n−2)! y. I took the exact four-photon disk amplitude on a fluxed D3: open-string metric (1+f²)g, coupling g_s(1+f²) and noncommutative phases. I expanded it at order D⁴F⁴. Both sides are polynomials in f² after clearing (1+f²)³, so two identities cover all orders. They hold to 10⁻¹¹ at 20 random complex momenta, including the structures where the flux contracts with hard photons. So the **six-photon disk coefficient equals the four-photon one**, with nothing fitted. The same test shows no two-minus F²ⁿ contact.

**One loop: agrees, NUMERICAL coincidence until explained.** The rule on −log y gives −(n−3)!. Elvang et al. [2006.08928](https://arxiv.org/abs/2006.08928) (5.13) has (−1)^{n+1}/(2ⁿ(n−1)(n−2)) summed over permutations. (They note this constant can be moved by a local counterterm, so it isn't a clean test.) That equals their own (5.12) normalisation times our rule, for every n from 3 to 8 and algebraically for all n. Their all-n formula is itself conjectural beyond six points. Theirs is dimensionally regulated open loops only, whereas half the string log y comes from closed exchange ([D379](../d379/SOURCE.md)). Why it gives the full coefficient is open.

## Prior art

Searched 2 January 2027: arXiv listings, web, the 87 INSPIRE citers of Green–Gutperle by title, and the papers below opened. I don't claim priority.

- **[Green–Gutperle](https://arxiv.org/abs/hep-th/0002011) §6, eqs (6.6)–(6.13).** Conjecture weights 1 and 2 as D₀h and D₁D₀h, for (∂Λ̄)⁴(∂²φ)² and (∂Λ̄)⁸. These lie in the same supermultiplets as our n=3 and n=4. They note that leading instanton powers match, without absolute normalisation. Our eight-photon polynomial is their (6.13) after correcting a slip: applying their own operator to (6.8) gives π², not π, in (6.10) and (6.13). As printed, (6.13) would give −1/(2ky). They state the range as 0≤w≤2.
- **[Bianchi–Morales–Wen](https://arxiv.org/abs/1508.00554) (4.14)–(4.17).** The same pairing structure for D⁴F²ⁿ at one instanton, for Sp(2N) on the Coulomb branch.
- **[2612.27028](https://arxiv.org/abs/2612.27028) (3.68)** derives both functions from an M5 loop for bulk three-form couplings. [2612.31208](https://arxiv.org/abs/2612.31208) §5.2 leaves the photon completion undetermined.
- **[Green–Wen](https://arxiv.org/abs/1904.13394)** have the bulk analogue from soft axiodilatons.
- Chen–Huang–Wen [1505.07093](https://arxiv.org/abs/1505.07093) treat Fⁿ without derivatives.

We found no earlier statement of the rule for n≥5, the closed form (2), its identity with the dissolved-instanton mass, or the all-order disk test.

## What would falsify it

1. A relative correction of order √g or 1/y to the charge-one **six**-photon amplitude.
2. A first correction to the charge-k **eight**-photon amplitude other than −1/(2πky).
3. A six-photon charge-two to charge-one ratio other than 3, or an eight-photon leading ratio other than 6.
4. An order-|f| or f² term in the dissolved annulus.

## Weakest step and smallest calculation

The weakest step is the lowering equation for n≥3. The smallest decisive calculation is the order-g correction to the charge-one eight-photon amplitude: it must be −1/(2πy), a *nonzero* target. A measure or vertex error that hides in "zero" would show up here.

Nothing here is observable in an experiment.

## Leaves open

- Does DBI τ̄γ⁴ exchange give c_n = −(n−2)(n−3) directly?
- Why does the open loop alone reproduce the full −log y tower?
- Does τ→τ′ also generate the next order, D⁶F²ⁿ, from its four-photon function? The disk amplitude in flux can test this now.
