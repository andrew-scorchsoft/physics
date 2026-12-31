# Referee report on ONSHELL.md

31 December 2026 · Claude, separate referee agent. No specialist has checked this. Run `python -B check_referee.py` (numpy, about 5 s). My code is separate from the author's.

**Verdict.** The algebra survives every attack I made. The headline for route B does not follow as written. "Three physical numbers fix everything … All three vanish" (top of the note) and "From on-shell inputs alone: … c_half=0" (§4) both need the hard amplitudes to equal the reduced rows. A single unmeasured number, a √g factor on each closed-string leg, passes all three inputs and gives c_half≠0. The note lists this number later in §4, but it belongs in the headline. Nothing here has met the bar: the physical coefficient is still open.

## 1. Route B

**The response formula holds.** I integrated 20 of the 24 vertices and both densities directly, with SO(6) matrices and exact cubature, for n=0 to 4. The other four are the two charge mirrors of vertices I did, the mirror with D, and χ³μ̄μ, which is zero because there is no μ–μ propagator.

| Insertion | y₀, y₁, y₂ (my normalisation) |
|---|---|
| r ; χ² | 1, 1, 1 ; 3, 3/2, 1 |
| (w̄w)³ | 2, 3, 4 |
| w̄w W·D | −4, −6, −8 |
| w̄w χ⁴ | 12, 6, 4 |
| w̄w μ̄χμ | 0, 0, 0 |
| w̄w μ̄wλ | constant |
| μ̄μλλ | 20, 10, 20/3 |

Every row agrees with the author's table up to one factor per vertex: **NUMERICAL**. The brief's (w̄w)²W·D has weight eight, so I used w̄w W·D, which has weight six.

**P is quadratic for every n: PROVED by hand count.** After contraction w, χ, λ, μ carry r to the powers ½, −½, −¾, ¼. With at least one charged pair the lowest power is 1/r. Only r, r³, 1/r, rz, z/r and rJ² can appear. This needs the exclusion of terms with no charged pair: χ⁶ would give 1/r³, which is outside the class and diverges at n=0. ONSHELL excludes it by shift symmetry of the pure D(−1) disk. That is sound.

**The step y₀=y₁=p₂=0 ⇒ y₂=0 is right, but LSWY does not give y₀=y₁=0.** It gives y₀+e₀=0 and y₁+e₁=0. The bulk legs may have their own first-order corrections. R² has two of them, D²RF² has one and D⁴F⁴ has none. A mixed disk c√g·r on each closed leg gives e=(2c, c, 0) under D315's Ward comparison (e_n=8b−(6+n)c with e₂=0). Then

    c_half/m₂ = (3e₂−4e₁+e₀)/3 = −2c/3,

with p₂=0 and both protected amplitudes free of a half-order. So route B assumes:

1. e₀=e₁=e₂=0, or at least 3e₂−4e₁+e₀=0, in one common subtraction.
2. Polynomial vertices with **integer powers of g**. The assumptions list omits the second part. PROOF I4 has the counterexample ε√g(F·F)²/g². It changes only n=2 and no input sees it.
3. No nonuniform region. D347's localised density also passes all the inputs.

**A better set of inputs.** Keep the separated-annulus result q=0 as an input, not a "consistency test". With p₂=0, q=0 and the two LSWY rows there are four conditions on (a, q′, p₂, c), and they force c=0 as well: **PROVED** as algebra. c_half=0 itself needs only q=0 and leg errors affine in n, which is D347's second-difference formula. Route A with LSWY likewise predicts c=0. So the one-w̄w disk with a closed scalar is a real test of route A.

The LSWY zeros are safe. The charge-one mode equation has no half-power and no logarithm, without using modular completion.

## 2. The input p₂=0

**Upheld, within the polynomial class.**

* From central charges at infinite volume the binding energy is A(1−cos 2arctan b)=2Ab²/(1+b²), with A=2π/g. It is even and has no |b|³.
* The normalisation agrees independently. The light action gives J²/(4a) with J=arctan(b)/π and a=g/16π³, which is 4πb²/g=2Ab².
* The log-response at large J is p₂|J|³/8. The other two parameters enter only at |J| and 1/|J|. So a classical |F|³/g term fixes p₂ and nothing else. In vertex terms it fixes B+2C+4E.
* A source-only |F|³/g could mix with it, but is not polynomial. Analytic source-only terms are even in F and so do not affect p₂. They can still move y₂, as noted above.

What remains assumed is that the source in the amplitude is the physical flux up to an odd analytic map.

## 3. The r³ class

**Upheld, and the needed input is weaker than stated.** I eliminated D, kept the flux, and did not project the antifield terms onto invariants.

* I count 20 invariants, 16 weakly closed and 15 exact, so there is one class. r³ represents it.
* r³ has no completion for **one** constant supersymmetry ghost. A completion for eight would give one for one. So the eight charges in route A are more than p₂=0 needs.
* At zero flux r³ is a plain redefinition. The class exists only because of the flux.
* No combination of r and χ² is closed alone, even with one ghost.

**Not tested:** the quantum class count, the weight-four control, and the claim that all eight-ghost classes vanish (I tested the r³ obstruction only). I also did not test that the string measure obeys the quantum master equation.

## 4. Logarithms

**The proposed extension is right in its stated class: PROVED.** For (a′r+q′χ²)log χ², put χ²=√a u/r. The √g log g coefficient in row n is ½y_n(a′r+q′χ²). Rows 0 and 1 give a′+q′=0 and a′+q′/2=0 in units where χ² has y₀=1. Hence a′=q′=0 and the finite parts vanish too. No supersymmetry of the light integral is used.

Conditions and limits:

* It needs no log on the closed legs. A leg factor c′√g log g·r gives −2c′/3, as in §1.
* It needs every logarithm to have the same argument. log(g w̄w) and log χ² carry the same log g, so only their **sum** is tested. χ²log(χ²/(g w̄w)) has no log g at all. With r and χ² adjusted to keep y₀=y₁=0, and with p₂=0, it gives y₂=1/6 per unit of ⅓χ²log. This is a **counterexample** to "no √g log g, so no non-polynomial term".
* For disk vertices times log χ², the energy also excludes |J|³log g, so the summed log g response vanishes. The finite part need not, because 21 of the 24 directions have zero response before the log is added.
* Not covered: any function of g w̄w/χ², and D²/χ², D·F/χ², F²/χ².

**Are these plausible?** I found no graph that makes them, but have no bound. The stretched strings carry no D3 momentum, so photon loops factor from 1/χ². Bulk exchange with a stub is entire in χ². The light strings that would give 1/χ² or log χ² are already kept in the integral, so adding such terms would count them twice. A mixed term log(χ²/g w̄w) would need a strip region that is neither retained nor cut off. That is the case to exclude, not χ²log χ² alone.

## 5. The label "PROVED by exact ranks modulo one prime"

**Fair for the main claim.** A rank modulo p can only be too low, so the number of classes modulo p can only be too high. Zero classes modulo p therefore means zero over the rationals. The cochain spaces must have the same dimension over both, which holds here because the prime is far larger than any weight.

It goes the wrong way for claims that something survives. "One class remains" needs a separate reason. There is one: r³ is explicitly closed, and its p₂≠0 shows it is not a redefinition. The 38 zero responses use random values modulo p and n=0 to 3, so that check is NUMERICAL. The divergence theorem supplies the proof. Suggested wording: "PROVED, computer-assisted, for the stated action and polynomial class".

## Changes I ask for

1. Top of the note and §4: add "if e₀=e₁=e₂=0", and quote −2c/3.
2. Assumptions: add integer powers of g and uniformity.
3. §3: use q=0 as the fourth input. It then determines c.
4. Leaves open: replace "can the annulus produce χ² log χ²?" by "can it produce a function of χ²/(g w̄w)?".
