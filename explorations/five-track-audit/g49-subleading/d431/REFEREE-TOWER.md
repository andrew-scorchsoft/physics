# Hostile review of the 2n-photon tower (D431)

2 January 2027, Claude, separate referee agent. Script: `python -B check_referee_tower.py` (28 checks, 2 s, no shared code). No specialist has checked this.

**Verdict: I could not break the formula. It is CONDITIONAL, not proved.** The tree-level rule and the leading instanton term hold. The step that fixes the 1/y terms has a real GAP: a D-term exists at every n I tested, and from n=4 constant translations do not exclude it.

## Criteria, set before opening TOWER.md

- **C1.** The coefficient must be an on-shell number: no poles and one structure.
- **C2.** My leading term from SWY (3.9), (4.19) must match, including 4π³.
- **C3.** The tree tower must come out of the disk with nothing fitted.
- **C4.** Something must exclude D-terms with a soft τ̄ leg. If linear supersymmetry can't, the symmetry must be named and tested at each n.

I worked out the leading coefficient, disk test and D-terms by hand first, and scripted them after reading the note.

## Findings

| Claim | Verdict |
|---|---|
| No poles in the two-minus amplitude; one structure | HOLDS |
| Leading term, k^{n−2}, 4π³ | HOLDS given SWY's measure. σ₋₁(k) is inherited: SWY print p(k)/k |
| Lowering equation from supersymmetry | **FALSE** for linear supersymmetry; CONDITIONAL with broken symmetries |
| Six photons: no power correction | CONDITIONAL |
| Eight photons: −1/(2πky) | CONDITIONAL, and KNOWN as a conjecture |
| Disk tower, all n | HOLDS, NUMERICAL |
| One-loop constant | GAP: string annulus not computed |
| Modular covariance | HOLDS |

### 1. Reducible graphs and what is predicted

Joining a charged four-photon vertex to DBI by a photon gives grade 8+8−4=12: three minus helicities, not two. So there is no pole to subtract. SU(2) allows one fully symmetric invariant of the brackets, so there is one number per n. Field redefinitions can't move it.

TOWER says lower-grade bulk mixing "cannot return to 8". That is wrong as written. The [holomorphy referee](REFEREE-HOLOMORPHY.md) found that the tadpole does reach grade 8. It enters four powers later, so the conclusion survives.

The helicity phase flips the overall sign, so the physical six-photon statement is a ratio:

**charged k / disk = −24 k σ₋₁(k) e^{2πikτ}, independent of y.**

These are E₂ coefficients.

### 2. The lowering equation

For a soft τ̄ plus 2n photons the grade is 16, which is the grade of δ⁸(Q)Q̄⁸G. I built such terms:

- **n=2:** ∫d¹⁶θ g(φ·φ)² gives the structure. This is SWY's §5 objection.
- **n=3:** ∫d¹⁶θ g(φ·φ)²W² gives exactly the six-photon structure. So linear supersymmetry leaves ∂̄f₃ free. A soft scalar with c·p⊥=0 leaves a nonzero remainder, so **constant translations exclude this term**.
- **n=4:** ∫d¹⁶θ g Λ̄⁸, with all eight gaugino components, gives exactly 24 times the eight-photon structure. Each leg enters as λ̃θ, so a soft scalar starts at order k. **It passes constant translations.** Dimension counting allows this from n=4 onwards.

The Λ̄⁸ term has a nonzero order-k remainder, so the rotation soft theorem excludes it alone. That theorem is the one [SEALED-TAU](SEALED-TAU.md) §5 lists as its first unjustified step. The eight-photon 1/y prediction needs a stronger symmetry than the six-photon one. I did not classify D-terms with more θ's on open legs, or combinations.

Given no D-term, the rest follows. Grade counting leaves only τ̄γ⁴ joined to f_{n−1}, so c_n is the same number in every sector. Two warnings:

- c₃=0 is read from the disk. A charged c₃≠0 would give six photons a 1/y correction. So "no correction" rests on that universality.
- In the neutral sector the equation already fails by a constant (∂̄Ê₂≠0). The argument assumes no charged version of that anomaly.

**S-duality can't replace this.** TOWER says duality allows extra terms only from n=8. That is true of holomorphic forms only. Derivatives of Maass cusp forms have the right weight from n=3. They change neither disk nor loop, and have power series in the charged sectors.

**Disk.** I repeated the flux test with my own kinematics: open-string metric, coupling (1+f²)g and noncommutative phases. The order-F⁴ term is flux-independent. At D⁴, the six-photon and higher structures, including flux contracted with hard photons, are fixed by one constant of modulus 1. So the tower is y→y/(1+f²), and the zero mode πy/6 enters with (n−2)!. This uses the open-string map. I did not evaluate [Wyllard's](https://arxiv.org/abs/hep-th/0008125) four-derivative terms on shell. "PROVED up to numerics" isn't one of our labels.

### 3. The half-order at six photons

Yes, SWY's structure would permit one. In the [polynomial class](../d367-onshell/ONSHELL.md), 2N photons see y_N=(p₀+Np₁+N²p₂)/(N+1). Then

**y₃ = (y₀ − 6y₁ + 9y₂)/4.**

So six photons test a new combination, but three zero rows (R², D²RF², D⁴F⁴) force it to vanish. This doesn't use holomorphy. If only the first two vanish, c_half(6) = (9/4) c_half(4) in units m_N√g, before any hard-vertex mismatch. So a six-photon √g calculation is not an independent test: both fail together.

It says nothing about order g.

### 4. Green–Gutperle §6

- They conjectured h^(1,−1)=D₀h and h^(2,−2)=D₁D₀h, for (∂Λ̄)⁴(∂²φ)², (∂Λ̄)⁴F̂⁺∂²F̂⁻ and (∂Λ̄)⁸, "up to overall constant normalizations". These are components of the n=3 and n=4 superamplitudes. So both functions are **KNOWN as a conjecture**, and "exactly one correction" at n=4 is theirs.
- Their evidence is the leading power of y only.
- **Their printed formulae have missing π's.** Applying their D₁ to their (6.8) gives −π²/36 in (6.10), not −π/36, and −8π²τ₂² in (6.13), not −8πτ₂². `check_tower.py` uses the corrected form and labels it "GG (6.13)". As printed, the relative correction would be −1/(2ky).

### 5. Duality and one loop

E₀=πy/6−½log y+… is modular invariant, so every covariant derivative is covariant, including the logarithm. At n=3 it is −(πy/6)Ê₂, with zero mode −πy/6+½.

Does one loop give ½? In Elvang et al.'s dimensional regularisation, yes in magnitude: with the same π⁴ and 4π³ I get π⁴(4π³)/2 per pairing. Phases hide the sign. But:

- They stress that this constant can be removed by a finite local counterterm. The string annulus must fix it.
- The open logarithm supplies only −¼log y. The other half comes from elsewhere, yet the open loop already gives the whole ½. A closed-channel constant would break the match. Nobody has computed it.

So this is suggestive, not a test passed.

### Route 3

The flux argument concerns two closed legs, not four hard photons. It assumes the relative annulus vanishes. It supports the exponent, not the prefactor.

## Requested edits

1. State that D-terms exist for n=3 and 4, and that n≥4 needs the rotation soft theorem.
2. Repair the bulk-mixing sentence.
3. Flag Green–Gutperle's misprints.
4. Relabel the disk result NUMERICAL.
5. Say that Maass forms defeat duality from n=3.
6. Add that SWY's printed p(k)/k contradicts every k≥2 entry in the table.

## Strongest objection

No microscopic calculation here goes beyond leading order. The smallest decisive one is the order-g term at charge one with eight photons. Zero, or anything but −1/(2πy), kills the tower. At six photons, order g must vanish.

**Leaves open.** Does the six-photon annulus give ½ once closed exchange is included? Does a full D-term classification at grade 16 leave any combination that passes both soft theorems?
