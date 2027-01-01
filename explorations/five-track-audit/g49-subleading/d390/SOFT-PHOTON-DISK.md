# D390: one photon, w†w and one soft dilaton on the D(-1)/D3 disc

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_soft_photon_disk.py` (10 s).
Sources opened: SWY 2602.21281v1 §2–3, App. A–B; [D379](../d379/COMPARISON.md); [ONE-DIRECTION](ONE-DIRECTION.md); [D393](../d393/BPS-ENDPOINT.md).

## Verdict

- **No O(q⁰) remainder.** At coincidence, the soft (99) wave, the soft dilaton and a general graviton–dilaton wave all equal the static rule on the W²F disc. NUMERICAL: the integral agrees with a second quadrature at one point, and the difference from the rule falls linearly in q.
- **D3-edge bubble: it equals the shift rule, difference 0.** One mark, no second closed wave (§4).
- This disc adds nothing to A_d at relative order y^(-1/2), and nothing to c_half. **E_avg and c_half are still not decided.**

## 1. The integral

Put w† at 0, w at ∞, the photon at z=1 and the wave at z. The D3 is on z>0 and the D(-1) on z<0. Nothing else moves, so there is one integral over the upper half-plane, exact in α′. With ζ=√z=ρe^(iφ), a=α′q_∥²/2 and β=α′k·q, the exponentials give

    (sin φ)^(2a) |(ζ−1)/(ζ+1)|^(2β),    l² = (k+q_∥)² = 2(a+β)/α′.                (1)

All three picture changers sit on the photon and the two halves of the wave, and then only matter terms survive. I kept every term for any e_MN with q^M e_MN=0. For (99) the spin part is

    {[1−a(1+cos θ)] [kε]/(z−z̄)² − α′B/(2|z||z−1|²)} × (1),   θ=2φ,                (2)

with [kε]=k_μ ε_ν w†σ^{μν}w and B=(k·q)[qε]−(ε·q)[qk]. The w†w part is odd under swapping w† and w, so it integrates to zero (by hand for (99); for general e a pointwise check, not kept in the script).

**Open ends**

| End | Treatment |
|---|---|
| wave → photon, l²→0 | continued in a+β; the residue is the DBI/Maxwell cubic |
| wave → D3 edge, 1/q_∥² | continued in a; no pole at coincidence (§4) |
| wave → D(-1) edge | no momentum regulator: drop 1/δ, and log(1/δ) times O(k·q) from the retained x |
| wave (or photon) → w, w† | retained w; coefficient vanishes as q→0 |
| w†w merge at the D(-1) | same as wave → D(-1) edge, by conformal symmetry |

**Picture changers.** Let Ψ be the wall for moving one changer from a wave half to a point p. I checked

    (all attached) − (one at p) = dΨ                                              (3)

with the photon present, at generic momenta and polarisation, to 10⁻⁸. This fixes all relative signs. At O(q⁰) the finite part of Ψ is non-zero in a one-sided chart and **zero in the mirror average**, at both edges. ξ¹ exchange also averages to zero, so the plain all-attached integral is the right one at O(q⁰). NUMERICAL for the wall; CONDITIONAL on the average being an allowed chart.

## 2. Ordered soft limit

q=tq̂, k·q̂≠0, so a/β→0. Amplitudes are divided by the unmarked disc [kε].

| Wave | Photon pole | Contact | Total | Static rule |
|---|---|---|---|---|
| (99) | +¼ β/(a+β) | 0 | **¼** | ½g_B∂_g on g_o^(3)∝√g_B: ¼ |
| dilaton D=−2T₉+H | −½ | +½ | **0** | −½ (coupling) + ½ (momentum rescaling) = 0 |
| general e | Maxwell in G=1+2e, Φ=½tr e | −(eF+Fe), frame rotation | as the rule, including its 1/t pole | |

- The ¼ has a clean origin. The continued region round the photon gives −¼ a/(a+β). Setting a→0 before β would give a different number.
- This is D379's leg rule. The dilaton is half of U+V up to normalisation, and its pole cancels the Z=y factor.
- **Checks on the integral.** At a=0.8, β=0.7 two region splittings agree to 10⁻⁹, and a separate nested quadrature to 5×10⁻⁴. The (99) and dilaton limits were also derived by hand.

**Decoupling**

- *Photon ε→k:* zero to 10⁻⁷ at finite momentum, so it holds off the poles. The pole part vanishes too, since B and [kk] vanish identically.
- *Graviton e=qξ+ξq, ξ normal:* zero to 10⁻¹².
- *Same, ξ along the brane:* **not zero.** It tends to 2ξ·k [kε], which is the shift of x₀. It drops out only after ∫d⁴x₀ over all discs, including the pure D(-1) disc.

## 3. What the remainder multiplies

| Structure | Coefficient at O(q⁰) | Status |
|---|---|---|
| w†σ^{μν}w F_{μν} | 0 | NUMERICAL |
| w†w | 0 | by parity, §1 |
| α′k·q · w†σ^{μν}w F_{μν} | vanishes in the limit; −½ for (99), +1 for D | depends on the δ cut |

The last row is a cut-dependent contact, not a prediction. At fixed Einstein scale α′k·q grows like √y. So it vanishes only because q→0 is taken first, as D379 says.

**In y.** The deficit of this source is zero at relative order y⁰, so it cannot combine with the half-order terms. D309: (A,…,F)=(0,0,0,0,0,0). In c_half units: 0. For scale, a relative deficit r at y^(-1/2) would give E=−4πr, a shift of 2r.

## 4. The D3-edge bubble without the photon

One wave, k_∥≠0, one changer at p on the w side. Cut the strip at θ=ε. In units 1/(4πi), with K(p)=(1+p)/(1−p),

    wall constant       = +tr(eD) K(p) ε^(2a)
    massless strip      = −tr(eD) K(p) ε^(2a)
    auxiliary branch    :  no 1/θ term, so no pole of its own                     (4)

- **Sum 0 at every ε, p and a.** The all-attached form is even in θ, so its 1/θ coefficient vanishes, and (3) gives the rest. PROVED given (3), which is checked numerically to 10⁻⁶ on this disc.
- **Who carries it.** In Siegel gauge the longitudinal photon carries the whole strip constant: a vertex of order k_∥² against 1/k_∥². If k_∥=0 is set first, that strip is lost and the algebraic auxiliary field must supply the same number, as ξ¹ does at the D(-1).
- **Compared with the D(-1) edge.** There the wall constant is −tr(e)(1−p)/(1+p). It has the same form, with tr(eD) replaced by −tr(e).
- **For the physical dilaton** (ℓ normal) tr(eD)=0. The wall and the strip vanish separately.
- **Full (99) value:** Q Γ(½−Q)/[4√π Γ(1−Q)] with Q=−a, which tends to 0.

So condition (c) of [ANNULUS-K](ANNULUS-K.md) holds **on this disc**. [REVIEW-JOINED](../d391/REVIEW-JOINED.md)'s "no leftover" for one mark is confirmed, and is exact. I did not compute the bubble on the annulus.

## 5. Cancelled poles that leave something finite

The D393 warning is right in principle, and **this disc has an analogue at its own order.** Displace the D(-1) by x and put v=x/2π (α′=2). The one-wave w†w disc then has a D3-scalar pole

    (i/2πa)[2 v·e·q_∥ − ½(1−2a) tr(eD) q·v].                                       (5)

For the dilaton the pole cancels and leaves (i/4π) ℓ·v, of size 1/t. It is the D3 moving by (i/2)ℓ, the coordinate shift hidden in e. Size and sign both match.

- Alone it is a shift of x, a total derivative.
- With a second dilaton on the pure D(-1) disc the shift gives +πy ℓ₁·q₂, and the λ term −2a_pλ of [DILATON-MARKS](DILATON-MARKS.md) gives −πy ℓ₁·q₂. They cancel. CONDITIONAL on that quoted λ term.

**The warp effect itself is not present here.** It needs a D3 boundary and a D(-1) boundary joined by closed strings, so it starts on the annulus, with one more g_B. Two cautions. Its 1/b⁴ with b²~α′/√y can undo that factor in the collective integral (power count only). And a 1/q_∥² pole could cancel its q_∥². This disc says nothing about either.

## 6. Two waves

Not computed. What could appear in the W²F disc at O(q⁰) with the first wave soft:

1. Products of photon poles. These follow the sequential leg rule of D379 §4.
2. Closed collision: numerator O(q), denominator q·p, pole 1/(q+p)². It vanishes if the hard one-point current is conserved.
3. Both marks at the D3 edge: the scalar tree of REVIEW-JOINED. Its dilaton part is the shift in §5.
4. A pole-free local constant. **Nothing here fixes it.**

The bosonic coupling shift in [PRIOR-MARKS](../d393/PRIOR-MARKS.md) has no analogue on the pure D(-1) disc. There the superstring gives ¼ for two (99) marks, and a bosonic-size shift would give 0. CONDITIONAL on Agmon's amplitude as used in ONE-DIRECTION. It is not tested on W²F.

## What was assumed

- NS exchange only, one wave, h=0 for the photon disc. At h≠0 I did only the w†w disc, to first order in x.
- Finite parts at the D(-1) edge are taken in the strip angle.
- Each w leg has static weight zero after normalisation (ONE-DIRECTION §1).

**What this rules out.** A half-order term from a photon-leg, auxiliary-field or wall leftover on the one-mark W²F disc at coincidence.

**Strongest objection.** At h=0 the brane is flat, and a low-energy theorem would predict this agreement. The result shows the string calculation has no hidden contact. It does not test two marks, Ramond legs or the annulus, where E_avg could still hide.

**Best next calculation.** The W²F disc with two dilaton waves, first q→0 at fixed p, to find the constant in item 4 of §6. Formula (1) extends with one more integral over the half-plane.

**Leaves open.** On the D(-1)/D3 annulus, does a soft dilaton's cancelled D3 pole leave more than a shift of the brane position?
