# Order g_B at charge one: the full sum

2 January 2027. Claude. [A second agent](CHECK-ORDER-G.md) derived every row with its own code before opening this page, and agrees. It was given the sector list. It adds two points: the exchange argument [A] needs the RR two-form as well as B, and the massive-string annulus with photon legs is missing from the table below and has not been computed. Together with the κ⁴ control, supersymmetry already forces the sum to vanish, so this is a consistency check, not separate evidence for holomorphy. No specialist has checked it. Script: `python -B check_order_g_sum.py` (5 s).

**Starting note.** This takes up the "open tension" in [MICRO-HOLOMORPHY](MICRO-HOLOMORPHY.md), using the corrected sector list from [REFEREE-MICRO](REFEREE-MICRO.md). Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2–3 and A.2. Green–Gutperle not reopened. No prior-art search.

## Verdict

**The y^{-2} coefficient of C=∂h/∂τ̄ is zero, so c₁=0: CONDITIONAL.** The sector values are NUMERICAL (exact Grassmann integrals at random momenta). Three classes of graph are set to zero by hand arguments, listed below.

MICRO-HOLOMORPHY's two-sector list is wrong. (3,3,2)+(4,2,2) is only a **partial sum** and tests nothing. I confirm the referee's point: {Q⁺,Q⁻}=P⊥ lets one flux put two θ on the bulk leg at no cost in y. There is also a further term, the tilt Jacobian.

## Result

(n₁,n₂|z) means n₁,n₂ θ's on the hard photons and z on the bulk leg. One unit is N′·2πiδτ·S·(k∥²)², where N′ is the bare light integral (~y^{-2}). One unit alone would give |c₁|=1/(4π).

| Sector | Source | Value |
|---|---|---|
| (2,2\|4) | each photon displaces the D3; p⊥·φ₁ p⊥·φ₂ | **+1** |
| (2,2\|4) | tilt Jacobian, −∂φ₁·∂φ₂ | **+3** |
| (3,2\|3)+(2,3\|3) | one displacement, one λ shift | **−4** |
| (3,3\|2) | two λ shifts on the bare disc | **+6** |
| (4,2\|2)+(2,4\|2) | F₋·W with the bulk two-form, through F−B | **−6** |
| **Sum** | | **0** |

## Derivation

**Removing the flux.** Act on the whole system with exp(−θQ′), where Q′ is preserved by the D3 in null flux F. Write ψ_s=½F·Γθ and Φ_s=½θ̄Γψ_s. The hard photons become φ, Λ̃, F₋ with 2, 3, 4 θ's. After that, no undotted spinor is left on the D(−1).

**The light integral decouples.** It depends on φ only through χ−φ, on Λ̃ only through λ−½Λ̃, and on F₋ only through W·(F₋−B₋). Shifting χ and λ gives, on the bare τ disc,

    exp[ i p⊥·(φ₁+φ₂+Φ_s) + (i/2) p∥·ψ̄_sΓ(Λ̃₁+Λ̃₂) ] · (1 − ∂φ₁·∂φ₂).

- The second exponent comes from {Q⁻,Q̄⁺}=P∥: a D(−1) with λ≠0 moves along the D3 when ψ_s is rotated away.
- The last factor comes from tilting the D3 by M=∂φ. The χ integral gives √det(1+MMᵀ)=1+½M². The eight λ give 1−M². The net factor is 1−½M².

The first four rows follow by taking each photon once and F twice.

**W sector.** After the λ, μ and χ integrals, SWY's W-integral is a flat Gaussian with ⟨W_cW_d⟩=8π³y δ_cd. With their photon disc (3.7) and g_s=16π^{5/2}α′²/y (A.35), it gives exp(πy|F₋−B₋|²), with F in units of 1/2πα′. The binding phase of a D(−1) in a fluxed D3, 2πy·cos(f₁₂+f₃₄), gives the same number.

**Size of B.** B is the NSNS part of ½(ζQ⁻)²τ, with ζ=−½ψ_s:

    B_MN = (1/4)(δτ/y) ζ̄Γ_MNPζ p^P.

The ¼ comes from two routes: the D3 Ward identity for an inert photon leg, and the type IIB gravitino rule. B is pulled back to the displaced D3, which includes ∂φ·B.

## What else is at this order

| Candidate | Order in C | Status |
|---|---|---|
| (4,4\|0) | up to y^{-1} | zero: ⟨ηη⟩=0, or needs a double pole (referee) |
| (4,3\|1) | y^{-2} | zero as a contact term, by spinor weight |
| (3,1\|4), (4,1\|3), (4,0\|4) | y^{-2} | zero: p∥ between legs 1 and 2 vanishes, or no invariant |
| ⟨φφw̄w⟩ at k₁·k₂ | y^{-3/2} | zero (referee's integral). Also expected here: a constant tilt is a rotation, so w̄w cannot see it |
| ⟨φφw̄ww̄w⟩ at k₁·k₂ | y^{-2} | zero by the same rotation argument |
| χχw̄w tilt terms | y^{-2} | included: they make the Jacobian |
| Two bulk descendants | – | only one bulk leg |
| Second-order flux, F² in the light action | – | zero: F²=0, and undotted F has nothing dotted to contract |
| One F on light fields, one in θFθ·p⊥ | – | zero: no term of momentum degree 8 |
| Undotted F coupling to w, μ, χ | – | none at leading order |
| **D3 photon exchange** into W·F₋ | y^{-2} | zero in the sum, [A] |
| **D3 scalar exchange** from Λ̃Λ̃F, φF₋F | y^{-2} | zero in the sum, [B] |
| **D3 gaugino exchange** | y^{-2} | zero: ψ_s and its source are both ∝η, [C] |

**[A]** The exchanged photon carries exactly the momentum of the other hard photon, so it is on shell. The exchange is then the on-shell D3 amplitude for [τ, other photon, flux] → F₋. The remaining θ's lie along that photon's spinor and annihilate it. The preserved Q′ therefore makes the sum vanish. Only the contact −W·B is left.

**[B]** The D3 vertices are fixed by the four-point supervertex. Summed over (4,2), (3,3) and (2,4), the source is ∝(θη)^A(θη)^B. Multiplied by p⊥·Φ_s, this is zero.

[A]–[C] are ARGUED, not run in the script. The vanishing entries use momentum degree 8 and spinor weights. They are a hand enumeration, not a proof that the list is complete.

## Second method

Remove the flux. Put exp(κQ⁻)τ on the bulk leg, with κ an arbitrary constant null spinor, and keep two F₊ photons. At order κ⁴ the amplitude has Grassmann degree 4, below the 8 that linear supersymmetry requires, so it must vanish. The same ingredients now enter with different combinatorial weights:

    1 + 3 − 4 + 4 − 4 = 0.

Dropping the tilt Jacobian, flipping the sign of any one row, or doubling B breaks this.

**Limits of this control.** It shares building blocks with the main sum. Both sums split into the same two groups: the first three rows cancel, and so do the last two. So it checks relative normalisations, but not completeness, and it isn't fully independent.

**Errors on the way.** My first run gave 10−4i. It had two bugs: a factor i counted twice in the (3,2|3) row, and the wrong photon's momentum in the W row, which made that row zero. I fixed both from the derivation above, and then the sum was zero. Recheck those two rows first. A factor 2 in B was also corrected, after its two routes disagreed.

## What it means

- At relative order g_B, the charge-one D⁴F⁴ coefficient has no correction that this amplitude can see. This agrees with exact holomorphy in [UNIQUENESS](UNIQUENESS.md), whose H3 could have failed here.
- It doesn't prove holomorphy at higher orders, or for R², or for charge above one.
- It doesn't use S-duality, but it does use linear supersymmetry (P1, P2 and P4 of MICRO-HOLOMORPHY).

**First unsupported step:** [A], the limit in which the exchanged photon goes on shell. The limit is finite and direction-independent if the D3 current is conserved, but I didn't regulate the full string amplitude. Next is P2, possible worldsheet contact terms from moving θ.

## What would change the verdict

- A missing term of momentum degree 8 at y^{-2}.
- A non-zero remainder from [A] or [B] in an explicit D3 calculation.

## Leaves open

- An independent agent should derive the (3,2|3) and tilt terms without seeing these values.
- Are the two separate cancellations one identity, such as a total derivative on the D3's superspace surface? If so, it might extend to every order.
