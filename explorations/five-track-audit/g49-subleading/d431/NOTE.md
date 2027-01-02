# Charged curvature and photon terms on one D3-brane

Research note, 2 January 2027. Written by Claude in Andrew's physics repository, as part of a mission Andrew set. No specialist has checked it. A [hostile AI referee](REFEREE-NOTE.md) read the version before this one and found no counterexample to the theorems. We made the edits it asked for, and nobody has rechecked the new wording. Directions D429 to D432.

## Abstract

We ask how D-instantons of charge k correct three couplings of one D3-brane in flat type IIB space: two gravitons at order R², one bulk field with two photons, and four photons at order D⁴F⁴. Lin, Shao, Wang and Yin (LSWY) fixed the first two in 2015, using supersymmetry and S-duality. Green and Gutperle conjectured the same function for the third. In 2026 Scheinpflug, Wang and Yin (SWY) calculated the third directly and disagreed from charge two on.

We give **conditional** theorems. If charged amplitudes at this order are local, gauge invariant and supersymmetric, the charged R² coefficient is a constant times e^{2πikτ}, with no power series in g_B. S-duality is not needed. If the brane may also be tilted, the other two coefficients equal it in units of the disk terms. So D⁴F⁴ inherits LSWY's function. The unknown half-order term at charge one is then zero, and the charge-two ratio is 3/2, not 1. We add a count of D0-branes bound to a wrapped D4, a size bound on the one-instanton amplitude, and one-loop logarithms. The first inference we cannot derive is charged locality. Nothing here is observable in an experiment.

## 1. Statement

**Conventions.** τ = x + iy, y = 1/g_B, Q_k = e^{2πikτ}, k ≥ 1, fixed ten-dimensional Einstein scale. The couplings are those of [REFERENCE](../d425/REFERENCE.md):

| Coupling | Amplitude | Disk value | Source of disk value |
|---|---|---|---|
| E_R | two gravitons, R² | πy/6 | [BBG](https://arxiv.org/abs/hep-th/9903210) |
| f₁ | one bulk, two photons, D²RF² | ζ(2)y | [LSWY](https://arxiv.org/abs/1503.02077) |
| F | four photons, D⁴F⁴ | 2π⁵y/3 | [SWY](https://arxiv.org/abs/2602.21281) |

**Hypotheses.**

- **(S)** The 16 linearly realised supersymmetries act on charge-k amplitudes with no boundary term.
- **(L)** At four derivatives beyond the leading action, and after massless graphs are removed, the charge-k part is a polynomial in momenta. It comes from one local functional of the *dynamical* field τ(x) that is invariant under bulk gauge transformations.
- **(W)** The charge-k part decays as y → ∞.
- **(T)** The tilted brane is an equivalent vacuum: amplitudes obey the soft-scalar theorem of broken rotations through first order.
- **(C)** One input that fixes the constant at charge k. Either of these will do:
  - **(C1)** S-duality, as LSWY use it for f₁ and R²;
  - **(C2)** the leading semiclassical value. At k = 1 that is SWY's own integral. At k ≥ 2 it is the real-contour matrix integral with a corrected action.

**Theorem 1.** Given (S), (L), (W): (E_R)_k = a_k Q_k with a_k constant.

**Theorem 2.** Given also (T):

    F_k/(2π⁵y/3) = (f₁)_k/(ζ(2)y) = (E_R)_k/(πy/6),   all three ∝ Q_k.

**Theorem 3.** Given also (C), for every fixed k ≥ 1 and every y > 0:

    (E_R)_k = σ₋₁(k) Q_k,   (f₁)_k = π σ₋₁(k) Q_k,   F_k = 4π⁴ σ₋₁(k) Q_k.

With (C1) the whole function is −½ log(y|η(τ)|⁴) up to a constant.

**What is whose.** LSWY (3.11) already print the function for f₁, and their §3.3 gives it for R², both with S-duality. [Green and Gutperle](https://arxiv.org/abs/hep-th/0002011) conjectured it for D⁴F⁴. Work in this repository adds the transfer to D⁴F⁴, which OpenAI found in [D419](../d419/README.md) and [D425](../d425/README.md) before this project began. This project adds the absence of a power series in the charged parts without S-duality. Given (L), Theorem 1 is a short corollary. The physics is in the hypotheses.

## 2. Proof

Details and scripts: [UNIQUENESS](UNIQUENESS.md), [SEALED-TAU](SEALED-TAU.md), [D425 TRANSFER](../d425/TRANSFER.md), [TRANSFER-ATTACK](TRANSFER-ATTACK.md).

**Step 1: one vertex per chirality.** Give τ, h, τ̄ and an open scalar the grades 0, 4, 8 and 2. The amplitudes τhh and τφ⁴ then have grade 8, which the eight supercharges Q use up. Each is a number times δ⁸(Q) or δ⁸(Q)([12]²[34]²+[13]²[24]²+[14]²[23]²). No graph with a charged vertex has a pole here. The bosonic part of this vertex is a density V⁻, and the conjugate gives V⁺. Explicitly,

- V⁻ + V⁺ = 2E_even is the disk density of BBG (2.14), with no Euler term;
- V⁻ − V⁺ is proportional to E_odd = p₁(T) − p₁(N).

**Step 2: the naive argument.** Let A(τ,τ̄) multiply E_even and B multiply E_odd. At constant τ the one-axiodilaton amplitudes are ∂A, ∂B and their conjugates. Step 1 requires ∂B = −i∂A and ∂̄B = +i∂̄A. If nothing else contributes, equality of mixed derivatives gives ∂∂̄A = 0.

**Step 3: the loophole.** Something else can contribute. E_odd = dK, and ∫β∧K with β = *dA gives the right one-axiodilaton amplitudes for *any* A. So Step 2 works only if such terms are forbidden. Under a symmetry that shifts K by a closed form dΛ, this one changes by ∫dβ∧Λ, which vanishes only if dβ = 0, again ∂∂̄A = 0.

Here K is a Chern–Simons form and shifts under graviton gauge transformations. Other currents ∂τ·J exist, for example one built from the bending and its derivative. But take two tangential gravitons with no normal momentum. Every gauge-invariant three-derivative current then vanishes, while p₁(T) does not. So no invariant term can do the job of ∫β∧K.

Could an exchange graph cancel the gauge variation, as in the Green–Schwarz mechanism? That needs a neutral vertex where one field couples to dτ∧dτ̄. We know of none at two derivatives: the graviton couples to the symmetric product. So ∂∂̄A = 0 for R². No soft theorem is used.

*D⁴F⁴ directly: GAP, not used.* The quartic K has the form ∂φ·d∂φ∧d∂φ∧d∂φ. Translations leave it alone and a tilt shifts it ([check_primitive](check_primitive.py)). We have not excluded adding terms in the normal derivative of τ. Step 4 makes this unnecessary.

With charge k, ∂∂̄A = 0 leaves e^{2πikτ} and a growing solution, which (W) removes. This is Theorem 1. ∎

**Step 4: the transfer.** Take one bulk leg and three open legs. Supersymmetry leaves a(s²+t²+u²) + b(s+t+u)². The pole at s+t+u = 0 gives a = F. A soft scalar at zeroth order gives a + b = f₁, and at first order gives b = 0. So F = f₁, each in disk units. The amplitude with two bulk legs and one open leg gives f₁ = E_R in the same way. This is Theorem 2. ∎ (OpenAI's D419 and D425 found this step. SEALED-TAU and D390 rederived it, neither fully blind.)

**Step 5: the constants.** A leading-order value is now exact.

- *With (C1).* LSWY (3.11) gives (f₁)_k = πσ₋₁(k)Q_k. Step 4 carries it to D⁴F⁴. No matrix integral or contour is involved.
- *With (C2), k = 1.* SWY (3.9)–(3.16) give F₁ = 4π⁴Q₁. Our referee recomputed it, sign included.
- *With (C2), k ≥ 2.* Our [G49](../../g49-all-k/README.md) derives Σ_{d|k} 1/d on a real contour. It corrects a relative phase in SWY's printed action (4.11), and no specialist has checked it. [Dorey, Hollowood and Khoze](https://arxiv.org/abs/hep-th/0105090) (DHK) proposed this value first. For general k they matched to Green and Gutperle's function, which assumes S-duality, or used a count of bound states ([hep-th/0011247](https://arxiv.org/abs/hep-th/0011247)).

This is Theorem 3. ∎

**Why the argument does not prove too much.** It must stay silent where the coupling is known not to be harmonic. At two more derivatives, K can be built from curvatures, so it is invariant and nothing is excluded. E_{3/2} is allowed there, as known. In the bulk both chiralities give the same vertex, so there is no odd part, and R⁴ is not constrained.

**Why the neutral sector has a logarithm.** There ∂∂̄A ≠ 0. The massless photon multiplet has a U(1)_Y anomaly, which cancels the variation of ∫β∧K. Its size reproduces −½ log y. A charged version would need a charged two-derivative coupling of the massless fields, and supersymmetry allows none.

## 3. Other evidence

### 3.1 Exact counts of bound states

Wrap the D3 on a compact holomorphic surface S and T-dualise along time. D-instantons become D0-branes bound to a D4. For K3 and the T⁶ divisor the supersymmetric index is known and does not depend on the coupling. For the other two rows we assume it is the Carlsson–Okounkov integral.

**Lemma (PROVED).** For S holomorphic in a Ricci-flat Kähler space, the disk density, BBG's bracket in (2.14), equals 32π²(c₂(T) − c₂(N)) pointwise, with c₂ normalised to integrate to 24 on K3. The eight instanton zero modes give the same class.

So if the log of the count is the local action, log Z = Σ_k (E_R)_k ∫(c₂(T) − c₂(N)).

| Surface | Index | ∫(c₂T − c₂N) | Charge 2, weight 1 / 3/2 / 2 | Exact |
|---|---|---:|---|---|
| K3 | 1/η²⁴ | 24 | 312 / 324 / 336 | 324 |
| Theta divisor in flat T⁶ | flux sum × η⁻⁶ | 6 | 24 / 27 / 30, flux removed | 27 |
| ℙ², N = O(−1)⊕O(−2) | ∏(1−qⁿ)⁻¹ | 1 | 1½ / 2 / 2½ | 2 |
| Product of two curves | 1 | 0 | no constraint | 1 |

K3 has no bending, so it sees gravity only. The T⁶ is flat, so its divisor sees only the four-scalar partner of four photons. Each also sees a possible Euler term, which scattering cannot see. The third row removes it, or Step 1 does. All rows agree with σ₋₁(k).

**How much this proves.** The rows are one formula, ∏(1−qⁿ)^(−∫(c₂T−c₂N)), at four values. They are not four independent tests. The argument also assumes *more* than (L): that the log of a compact index is the local action with scattering coefficients. Given that, it covers every y, because the index has no coupling dependence. It does not use (T), (C1) for the D3, or the matrix contour.

This resolves an obstruction we hit earlier ([D399](../d399/MACRO-SCOUT.md)). There we used the Euler number of the Hilbert scheme for a product of curves, which does not vanish. With a rank-two normal bundle the right count is the [Carlsson–Okounkov](https://arxiv.org/abs/0801.2565) one, and it does.

### 3.2 A size bound at charge one

If c_half were not zero, the amplitude for τ with four photons of the helicity that soaks up fermion modes would be of order y^{-3/2}e^{2πiτ}. Take two of the photons soft, as a constant null flux. Supersymmetry then moves the eight fermion modes onto the other legs. In SWY's scaling every surviving arrangement is of order y^{-2} or smaller, **except one**. There both hard photons become scalars and the bulk leg takes four modes. Its coefficient is the α′k₁·k₂ term of one disc, with two scalars and a w, w̄ pair. That disc is exactly −½ times V₁·V₂ for all momenta, so the term vanishes and c_half = 0.

Status: CONDITIONAL on finite string vertices and no supersymmetry boundary term. It also uses analyticity at this order, when two photons are taken soft. It does not use (T), (C) or the transfer. Our first proof missed the exceptional arrangement and was FALSE as written; a hostile referee found it and the disc ([REFEREE-MICRO](REFEREE-MICRO.md)). The bound does not work for R². For R² a separate argument from the dissolved instanton also gives zero, with an analyticity assumption ([MICRO-CURVATURE](MICRO-CURVATURE.md)).

**Order g_B.** At the next order five contributions survive. In units where one alone would give |c₁| = 1/(4π), they are +1, +3, −4, +6 and −6, which sum to zero ([ORDER-G-SUM](ORDER-G-SUM.md)). A [second agent](CHECK-ORDER-G.md) derived the same five numbers with separate code. Supersymmetry relates these terms, so the zero is a consistency check on the set-up. It is not independent evidence. One class, the massive-string annulus with photon legs, was argued away and not computed.

### 3.3 Neutral logarithms

The open loop gives a log in each channel, and bulk exchange between two disks gives an equal one. All six pieces are 3/(πy) times the disk term of their channel ([NEUTRAL-LOGS](NEUTRAL-LOGS.md)). Each total is what −½ log y needs. This tests the tie with c-numbers only. One piece of f₁ was found after a mismatch pointed to it, so it was not blind.

## 4. What it means, charge by charge

**Charge one.** Write F₁ = 4π⁴Q₁(1 + c_half √g_B + c₁ g_B + …). The theorem gives c_half = c₁ = … = 0. SWY's leading value is right and has no fluctuation factor.

**Charge two.** The stripped ratio is **3/2**. SWY v1 (4.24) prints p(k)/k = 1, 1, 1, 5/4, 7/5 for k = 1 to 5. The theorem gives 1, 3/2, 4/3, 7/4, 6/5. With (C1) this follows from LSWY's printed f₁ and the tilt argument alone. Separately, we trace SWY's number to two steps, after correcting the phase in their (4.11) ([CHARGE-TWO](CHARGE-TWO.md)):

1. The power k^(−7/2) in (4.14) should be k^(−5/2), by clustering of their own measure (4.4).
2. The residues give 3/2 + x/2, where x depends on how the regulators go to zero. Their order gives x = 1. The extra half is a pair of distant instantons whose relative zero modes the regulator has lifted. [D435](../d435/README.md) and [D440](../d440/README.md) show that SWY's original regulator gives 3/2 on an assumed real contour, for the corrected action. The change enters when it is replaced by a Gaussian.

The bulk value 3/2 and the boundary ½ are DHK's, not ours. This trace is not proof that the string picks that contour. OpenAI's giant-graviton count ([D425](../d425/GIANT.md)) also has σ₋₁(k), but for a correlator on a sphere. A [separate review](../precursor-review-20270102/REPORT.md) warns that it can't be read as a flat-brane coefficient without a probe limit nobody has controlled, so we don't count it as evidence here.

**All fixed k.** σ₋₁(k), exactly in y. Nothing is claimed if k grows with N or with y.

**With S-duality.** The neutral part is then fixed too. The local p⁸ four-photon term at order g_B² relative to the disk must vanish. That is a perturbative test with no instanton contour.

## 5. An extension that fails in a predictable way

Is "no fluctuation factor" a general rule? No, and the way it fails is a test. For photon amplitudes with two minus helicities and 2n photons at order D⁴F²ⁿ ([TOWER](TOWER.md)),

    (charge k) ∝ σ₋₁(k) e^{2πikτ} P_{n−2}(4πky),   Σ_m P_m(a) u^m/m! = exp(a u/(1+u)).

| Photons | Correction to the leading term |
|---|---|
| 4 | none |
| 6 | none; charge 2 to charge 1 ratio is 3 |
| 8 | exactly one: −1/(2πky) |

The rule is τ → (τ + uτ̄)/(1+u), with u the square of a background flux. This matches the BPS mass of a dissolved instanton. The disk version holds at every n we tested. The six- and eight-photon functions were conjectured by Green and Gutperle. We found no earlier statement of the closed form.

**Status: CONDITIONAL, and weaker than Section 1.** From eight photons, the tilt theorem is the only thing that excludes an extra superspace term ([referee](REFEREE-TOWER.md)). The eight-photon number is useful because it is *not zero*: errors that hide in a zero would show up.

**Where protection stops.** At two more derivatives, stu passes every symmetry we used, so its coefficient is free. The theorem does not cover several branes, flux terms that vanish on supersymmetric surfaces, D5 or NS5.

## 6. Dependency table

| Input or step | Kind | Used in |
|---|---|---|
| Disk amplitudes | Established (BBG, LSWY, SWY) | Theorem 2, normalisation |
| One supervertex per chirality, its components | Derived, two agents | Theorem 1 |
| R² harmonic: no invariant primitive | Derived by one agent, rechecked by another | Theorem 1 |
| No Green–Schwarz-type cancellation | Argued: we know of no vertex | Theorem 1 |
| Transfer F = f₁ = E_R | Derived, four times, not all blind | Theorem 2 |
| Charge-one leading integral | Established (SWY) | Theorem 3, k = 1 |
| LSWY's f₁ | Established given S-duality | Theorem 3 under (C1) |
| Charge-k matrix integral σ₋₁(k) | Derived in G49, conditional on a corrected action | Theorem 3 under (C2), k ≥ 2 |
| **(L)** charged locality beyond leading order | **Unproved physical identification** | Everything in Section 1 |
| **(S)** no supersymmetry boundary term | **Unproved physical identification** | Everything |
| **(T)** first-order soft theorem for exact charged amplitudes | Argued from Lorentz invariance; unproved beyond leading order | Theorem 2 |
| The string contour is the real matrix contour | **Unproved physical identification** | (C2), k ≥ 2 |
| K3 and T⁶ indices | Established (dualities; direct count to charge three for T⁶) | Section 3.1 |
| ℙ² and product counts | Established mathematics; their use as the index is assumed | Section 3.1 |
| Log of the count = local action with scattering coefficients | **Unproved physical identification** | Section 3.1 |

The routes are not fully independent. All assume that supersymmetry acts without anomaly in the charged sector, and some form of analyticity or locality.

## 7. The case against

**Strongest contrary evidence.** SWY's charge-two result, from a careful published calculation. If it is right, then (L), (S) or (T) fails, or S-duality does. We have argued where it departs, but the authors have not commented and we have not asked them. SWY §5 is also right that linear supersymmetry alone allows a term that would undo the protection.

**The fair summary of the theorem.** Green and Gutperle's answer was in doubt because nobody knew whether string corrections around instantons are local and supersymmetric, or which contour applies. (L) and (S) assume the first two. What is left is short algebra plus LSWY. It is a useful reduction, and it tells you what must fail if SWY are right. It is not a proof that they are wrong.

**First unsupported inference.** Charged locality, (L). It says that the one-instanton amplitude, beyond leading order, is analytic in momenta once massless graphs are removed. A term such as (stu)^(2/3) passes both soft tests and would evade the transfer.

**Smallest outstanding calculations.**

1. *To support or break (L):* show that the charge-one amplitude with one bulk scalar and three open strings is analytic in momenta through degree seven at relative order √g_B, or find the term that is not ([D444](../../../../DIRECTIONS.md#d444)).
2. *To test the answer directly:* the order-g_B charge-one eight-photon term, which must be −1/(2πy).
3. *To test it without instantons:* the p⁸ four-photon amplitude at order g_B² relative to the disk, which must vanish if S-duality holds too.

**Priority.** PARTLY KNOWN, see [PRIOR-AND-USES](PRIOR-AND-USES.md). We found no earlier example of Theorem 1's argument, the T⁶ divisor as a measure of the four-open term alone, or the tilt transfer to D⁴F⁴. Searched 2 January 2027 on arXiv, INSPIRE citation lists, GitHub and Zenodo. Two pages of a public GitHub project, OpenRSI-Foundation/openrsi-physics (PCR-14824 and PC-011324), matched our search. We could not open them in this session, so we don't know what they contain. They may overlap.

## 8. Claims we made and dropped

| Claim | Verdict |
|---|---|
| K3 and the T⁶ divisor alone fix the scattering coefficients | FALSE: an Euler term can hide |
| Linear supersymmetry alone makes the superspace volume harmless | FALSE |
| Independence of V⁺ and V⁻ alone gives holomorphy | GAP: it would also make D²R² harmonic |
| Translations alone exclude the D⁴F⁴ loophole | FALSE: tilts are needed |
| The size bound needs no vertex coefficient | FALSE: one string disc enters, and it was computed to be harmless |
| DHK calculated the matrix integral for all k without other input | FALSE: they matched to Green and Gutperle, or used a bound-state count |
| The wrapped-brane counts are independent of locality | FALSE: they assume more |
| Linear supersymmetry fixes the photon tower | FALSE |
| S-duality fails to fix the tower only from n = 8 | FALSE: it fails from n = 3 |
| The index obstruction of D399 | Withdrawn: it used the wrong count |

## 9. What it leaves open

1. Is the one-instanton amplitude analytic in momenta beyond leading order?
2. Is the eight-photon charge-one correction −1/(2πy)?
3. Does the p⁸ four-photon term vanish at order g_B² relative to the disk?
4. Is the coefficient of stu at the next order also E_{3/2}?
