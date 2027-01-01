# D390: testing one-loop background independence on the χ² slope

> **Update, 1 January 2027.** [D397 BI-ANALYTIC](../d397/BI-ANALYTIC.md) proves κ_w=κ_μ for the reduced strip forms used here (long stubs, small blobs), and [ANNULUS-CHAIN](../d397/ANNULUS-CHAIN.md) fixes the local sign that this script had chosen by a numerical minimum. Both still take the physical forms as given.

1 January 2027. Claude Opus 5.6, task "bitest". Script: `check_bi_test.py` (25 s). No specialist and no second agent has checked this.
Takes up BI of [MAP-CALIBRATION](MAP-CALIBRATION.md) §1. Uses the annulus correlators of [MU-SEAM](MU-SEAM.md), continued to two open χ's. SWY is [2602.21281v1](https://arxiv.org/abs/2602.21281v1).

## Prediction and criteria

Everything is per h=χ², at order g_B⁰. Write the light kinetic terms as K_w=h(1+zh) and K_μ=χ·Σ(1+uh). BI for m says

    S = −2z + 4u + A_mixed = 0,                                                     (1)

up to a common χ→χ(1+κχ²), with the pure D(-1) annulus supplying only the Jacobian of D(-1)'s own map. Then m=S.

- ZERO: |S|<10⁻³ in two sections, with pieces of order 1–50 and a visible failure if a wall is dropped.
- NON-ZERO: |S|>10⁻², stable as the stubs grow. Otherwise UNDECIDED.

*Order of work:* the task fixed the rule. I derived (1) on paper and had compared the two numbers κ below before I wrote these thresholds. The annulus and the sums came afterwards. So this isn't blind.

## Verdict

**S=0 in three sections, to 10⁻⁴, with pieces adding up to about 300 in size. NUMERICAL, CONDITIONAL on long stubs and on D(-1)'s own measure being flat (§4).** So m=0 passes, C doesn't move, and c_half gets no shift from this source. BI itself is still not proved. Only its χ² slope has been tested, with no λ, θ or photon.

## 1. The section

Strip coordinate s, with the χ's on the D(-1) edge.

- **Stubs.** A cubic has total strip length 2a. A disc with two χ's a distance x apart has length c(x), where c′(0)=0 and c=x+2a once x>2a. I choose c separately for w and for μ. c′(0)=0 is forced by sewing where the χ's meet.
- **Three χ's close together** form a blob on the pure D(-1) disc, with edge ρ(x,y)=δ→0. Its retained χ leg is cut there, the same way on both discs.
- **Picture changers.** NS: on the χ's. At χχ collisions, one stays on either χ with weight ½ and the other goes round the pair. μ strips longer than the stubs carry X₀. Five-point disc: {1,½(2+3)} or {½(1+2),3}, whichever sewing demands, with a wall between.
- **ξ¹** drops out. Its χχ coupling is +1 or −1 as the changer sits on one χ or the other, so the average is 0. It doesn't couple to μ̄μ (φ charge −3).

Each jump has a wall, computed from free fields (ghosts, φ, ξη, ψ).

- For three ψ's the ghost factors multiply to exactly 1.
- An explicit X(p) inserted in the μ̄μχ³ correlator reproduces the wall's size and sign at random complex p.
- On the annulus, bulk − d(wall) = bulk with X₀ on the Ramond strip, checked with full theta functions.

## 2. The pieces

With ⟨∂X∂X⟩ normalised as in SWY, f(s)=1/(2sinh²(s/2)) and C(s)=coth(s/2)=−∫f. Every 1/ε below cancels against a wall C(ε), which has no constant left over.

- **w disc, six points.** All three Wick pairings, with the cut w strip taken out:

      z = ∫₀^∞ c_w f ds + 2κ_w.                                                       (2)

- **μ disc, five points.** X₀ kills the cut μ strip, so c_μ can't matter:

      u = −2a + κ_μ.                                                                  (3)

  The −2a comes from the picture-changing wall at x=y, not from a strip.
- **κ_w and κ_μ** come from different integrals: a wall round the three-χ blob in NS, and a conditionally convergent bulk plus wall in R. They depend on the blob's shape.
- **Annulus.** With both changers on the χ's the spin sum is zero at every point. What is left is the retained w strip, and the Ramond region where X₀ sits on the strip, with its wall at T=c_μ(x). On the ground state the wall is −coth(x/2) dT.

I didn't expand the exact cylinder anywhere. Its zero is used only as the target.

## 3. The sum

| | I: a=7 | II: a=8, c_w≠c_μ, skew blob | III: a=7.5, changers moved inside the μ disc |
|---|---|---|---|
| κ_w (w disc) | 1.12066 | 1.11092 | 2.00120 |
| κ_μ (μ disc) | 1.12066 | 1.11092 | 2.00119 |
| z | −11.289 | −12.931 | −10.722 |
| u | −12.879 | −14.889 | −12.999 |
| −2z | 22.577 | 25.862 | 21.444 |
| 4u | −51.517 | −59.556 | −51.995 |
| annulus, NS (w strip removed) | 88.940 | 93.694 | 90.552 |
| annulus, R | −88.973 | −92.335 | −91.487 |
| annulus, R wall | 28.973 | 32.335 | 31.487 |
| **S** | **−0.0001** | **−0.0001** | **−0.0001** |
| S without the annulus wall | −29.0 | −32.3 | −31.5 |

The NS and R rows each depend on a long-strip cutoff that cancels between them. The remaining 10⁻⁴ falls in proportion to the collision cutoff. Giving the two discs different three-χ blobs would give S=3.5.

Analytically, with long stubs: A_mixed=2∫c_w f+8a. So S=4(κ_μ−κ_w). **The real content is κ_w=κ_μ.** Changing the blob moves both by the same amount (Stokes: bulk difference = d of the wall), so their difference is a single number. It is zero to 10⁻⁵, NUMERICAL.

**Stub length.** With short stubs the formulae miss about 25e^(−2a). That is massive levels in regions I dropped (two long Ramond strips, and X₀ corrections on the disc). Long stubs are a legitimate section, and it vanishes there.

## 4. What is not computed

- **The pure D(-1)/D(-1) annulus.** It doesn't know about the D3-brane. If it gave more than D(-1)'s own Jacobian, a D-instanton in empty space would have a position-dependent measure. Translation invariance forbids that. ARGUED, not calculated in this section.
- **Gauge volume.** Also D(-1) data: the neutral ghost modes see no χ. Its action on w is fixed up to a trivial symmetry (MAP-CALIBRATION §4).
- **κ.** It is a common χ→χ(1+κχ²), which C doesn't see.

**One photon (χ²F·W).** At zero momentum F sits on the D3 edge and factorises from the χ's. The same bookkeeping gives

    K_w = (h−ε)(1 + z h + 2a_F ε),     ε = F·σ,

so nothing is left unmatched and b=0 in this class of sections too. CONDITIONAL on the connected FF strip amplitude vanishing at order ε², which I took from the exact spectrum. On the annulus one photon drops out by tr σ=0. The λ- and θ-dressed rows aren't tested.

## 5. What it does to c_half

C moves by 3m, and a common slope m shifts c_half by m₂m with m₂=16/(5√π) ([REVIEW-CONTROLS](REVIEW-CONTROLS.md) (4)). Here |m|≲10⁻⁴, all of it numerical error, so the shift is zero. This removes one objection to the route's zero. It doesn't decide c_half.

## 6. Is BI proved in the literature?

**I found no proof for this case** (four searches and the papers below opened, 1 January 2027).

| Source | What it covers |
|---|---|
| Sen–Zwiebach [hep-th/9311009](https://arxiv.org/abs/hep-th/9311009) | Full quantum theory, measure included, for **closed bosonic** strings. Its closing section suggests applying the method to open-closed theory |
| Sen [1711.08468](https://arxiv.org/abs/1711.08468) | **Closed superstrings**, through the 1PI equations of motion |
| Sen [hep-th/9201041](https://arxiv.org/abs/hep-th/9201041) | **Classical** open theory. It says a quantum proof would have to include the change of measure |
| Erler–Maccaferri [1909.11675](https://arxiv.org/abs/1909.11675) | **Classical open bosonic**, non-perturbative |
| Sen–Zwiebach review [2405.19421](https://arxiv.org/abs/2405.19421) §5.6 | Calls the extension to open-closed **bosonic** theory straightforward. For superstrings it claims equal S-matrices from the 1PI action |
| Maccaferri–Ruffino–Vošmera [2305.02843](https://arxiv.org/abs/2305.02843) | Lists quantum open-closed background independence as future work |
| Agmon et al. [2205.00609](https://arxiv.org/abs/2205.00609) App. D | For a type IIB D-instanton, checks only that the **tree** quartic potential vanishes, and calls it "by no means obvious" |
| Sen [2012.00041](https://arxiv.org/abs/2012.00041), list on pp. 30–31 | Allows for a Jacobian from modes to collective coordinates and doesn't compute its dependence on position near another brane |

SWY assume it after (2.11), citing such papers. For shifting a D-instanton modulus in the quantum open-closed superstring, with the measure, BI is expected but I haven't seen it proved.

## What failed on the way

- Letting c_w grow linearly at x=0, or cutting the blob at x+y=δ, leaves a log ε. Both shapes break sewing.
- Using only the Ramond ground state in the pair wall on the annulus gave a false S≈440. The wall sees the whole trace.

## What this rules out

A free factor 1+mχ² from the D(-1)/D3 annulus, the light kinetic terms, or a picture-changing wall on the μ strip, at the accuracy above.

**Strongest objection.** Once the bulk spin sum vanishes point by point, S can only come from boundaries. So this tests that no boundary was missed, not new physics. A region missing from my list would be missing from the check. The equal weights at χχ collisions also matter: unequal ones bring in ξ¹, which I haven't done.

**Best next calculation.** The same test with two λ's: the slope of μ̄wλ at order χ², against the annulus with λλχχ. That reaches the θ- and λ-dressed rows, which C uses and this doesn't.

**Leaves open.** Is there a short proof that κ_w=κ_μ? With a written-out treatment of finite stubs it would make the χ² case of BI a theorem for this brane pair.
