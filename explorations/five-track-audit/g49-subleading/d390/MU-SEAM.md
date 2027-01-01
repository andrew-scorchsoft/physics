# D390: the picture-changing wall on the μ loop

> **Compared with the blind repeat, 1 January 2027.** [BLIND-MU](../d392/BLIND-MU.md) got the same seam without seeing this report. With equal edge parameters its W is (4l−2π) for a reference normal to the D3 and (6l−3π) along it, per power of g_s, divided by 2π. Those are this report's t_D(8l−4π) exactly, sign included, and both cancel against the retained w strip. What the blind agent adds: the cancellation in the physical amplitude needs **every** marked coupling to carry the same w rescaling. Its own sign relative to the disc was not settled independently.

1 January 2027. Claude Opus 5.6, task "museam". Script: `check_mu_seam.py` (35 s). No specialist and no second agent has checked this. A blind repeat is running separately; I have not looked at it.
Takes up [LEDGER](LEDGER.md) §4(a). Sources opened: Agmon thesis (2.84)–(2.117); SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.14)–(2.20), App. B.

## Verdict

- **The wall is there, and with a curved wall it is not zero.** On the D(-1)/D3 annulus it gives t_D(8l−4π), where l is the thesis's λ̃.
- **It cancels exactly against the retained w strip cut at the same curved wall.** This holds for every wall shape, every χ² and every dilaton reference vector.
- **The full one-mark annulus with no legs is 0**, which is the weight of the mixed measure. No contradiction and no missing piece.
- **A flat wall is a legitimate choice, not a hidden approximation.** There the seam and its partner are both zero. So ANNULUS-K and RHO-PARTNERS were entitled to drop the seam, *provided* the disc with the dilaton, w and w† uses the same flat wall.
- **With w†w: no k from this seam.** CONDITIONAL on factorisation and long stubs (§5). I did not integrate the whole seven-point wall.
- E_avg and c_half are not decided by this. One live objection to zero is removed.

**Test, set by the task.** The no-leg total must equal the mixed measure's y-weight, 0. Anything else would put a term of order Q₁y in E_avg, which SWY's constant leading term forbids.

## 1. Does the picture changer jump?

Disc with the closed string and two open punctures, total picture −2:

| Open pair | NS | Ramond |
|---|---|---|
| (-1)3, (-1)(-1) or 33 | 2, both on the closed string | 1 on the closed string, the other is X₀ on the strip |

The count does not see the brane type. The annulus interior has both on the closed string. So every Ramond strip next to the mark jumps, and no NS strip does (PROVED, counting). For a 33 strip the massless states form a continuum, so nothing is removed there.

## 2. The seam correlator

Strip 0<u<π, D(-1) at 0, D3 at π, length X=2πt. Let 8t_D and 8t_N be the dilaton polarisation's traces over the six DD and four ND directions, so t_D+t_N=1. With the reference vector and momentum along the D3, t_D=¾. With both normal, t_D=½.

For spin structure ν (ND directions see ν′: 2↔3, 4→1):

    g_ν = (4π/η⁶ϑ₄²) ϑ_ν(0)ϑ_ν′(0)² [t_D ϑ_ν(2u) + t_N ϑ_ν(0)ϑ_ν′(2u)/ϑ_ν′(0)] / E(2u)
          × ϑ_ν(p−u)E(p+u) / [ϑ_ν(p+u)E(p−u)].                                      (1)

**Size and sign come from the bulk, not from any target.** For each ν, t_D, t_N and generic u, p, X:

    F(both on the mark) − ∂_u g = F(one at p).                                       (2)

The two sides use different free-field correlators (⟨∂X∂̄X⟩ against ψ·∂X(p) plus c∂ξ(p), with twisted ND fields). NUMERICAL, 10⁻¹¹.

On the Ramond ground state, per orientation:

    g = 8π (t_D cot u + t_N / sin u),     F(one at p) = 0.                            (3)

The pure problem has 32π cot u. The NS ground state gives 8π(t_D+t_N cos u)/sin²u, also found from the twisted half-plane propagators. Because F=0 in (3), **μ gets no collective map at this order**. All of it sits on w.

## 3. Validation, then the mixed seam

The wall is the actual plumbing of thesis (2.86), (2.90): X=ln(α²l²sin²u), dX=2cot u du. Changing the two punctures to boundary-changing ones does not alter it.

| Annulus | From the code (l=6, exact walls) | Closed form | Large l |
|---|---|---|---|
| D(-1)/D(-1) | 72.86106 | 72.86111 | **16l−8π**, as in BLIND-SEAM |
| D(-1)/D3, reference along D3 | 27.3228 | 27.3229 | 6l−3π |
| D(-1)/D3, reference normal | 18.2152 | 18.2153 | 4l−2π |

Units: 2π is one power of g_s. The mixed entries are extrapolated in 1/α, because the first massive level falls only as 1/α. Another wall function f(β), the other picture changer, or another neck position gives the same numbers. The t_N part cancels between the two halves if both edges use the same l, and not otherwise.

So the concern in the ledger was right. The two flat-wall reports did not show that this number is zero.

## 4. The complete no-leg total

Keep χ≠0, so that w and μ have weight h. Then nothing is singular and the annulus can be cut into all its regions. All levels, exact theta functions, α=8:

| Piece (S units) | h=0, t_D=¾ | h=0.13, t_D=¾, l=200 and 90 | same, flat wall |
|---|---|---|---|
| interior, both changers on the mark | 0 | 0 | 0 |
| Ramond seam | 2181.545 | 875.752 | 0 |
| massive strips | 767.223 | 266.502 | 691.592 |
| edge walls | −1742.446 | −663.038 | −663.038 |
| edge strips (mark near a brane) | −15.726 | −28.554 | −28.554 |
| retained w strip | −1190.595 | −450.662 | 0 |
| **total** | **0.001** | **0.000** | **0.000** |

Retained μ strip: 0. Collar part of the ground state (PROVED, by parts):

    ½∫ g e^(−hX(u)) dX/2π + ½∫(NS density)(e^(−hX(u)) − e^(−hX₀))/(2πh) du = 0          (4)

for any wall with X=X₀=ln α² at both edges. So the leftover is zero, not just small.

**Companions.**

- *Computed here:* everything in the table. The interior vanishes pointwise by the spin sum.
- *ξ¹ exchange:* zero when the seam is averaged over the left and right picture changer, as the table does. The mixed version of thesis (2.109) also holds, so the unaveraged choice agrees.
- *Ghosts:* mixed strips have no massless ghost pair (SWY, after (2.14)), so there is no κ¹ or ζ loop here. The D(-1)/D(-1) ones are in [BLIND-SEAM](../d391/BLIND-SEAM.md).
- *Taken from elsewhere:* dropping 1/δ at edges, and the longitudinal photon's cancellation at the D3 edge ([SOFT-PHOTON-DISK](SOFT-PHOTON-DISK.md) §4, on a disc).
- *Not separately computed:* the same collar shift on the w⁴, Yukawa and photon discs. It is the map w→w(1+c), and its Jacobian is the w-strip entry. Then ∫d⁴w ∂_w(w e^(−S))=0 removes it row by row. CONDITIONAL on the strip lemma of [RHO-PARTNERS](RHO-PARTNERS.md) §2.

**Finite momentum.** Only the double fermion contraction survives the spin sum. It is O(p²), has no pole at either brane, and is the same number at every mark position and every strip length. So only massless states feed it. Its p²/h is the retained strip itself. Once that is handed to the w integral, the order of p→0 and χ→0 no longer matters here.

**Why the pure case keeps a constant.** There φ and θ are converted to physical x and θ, which adds the real weight g_s^(7/2). Nothing outside measures w or μ, since both are integrated over.

## 5. With w†w and χ²

**χ².** Done: (4) holds at every h. Taken alone, the seam's order-h part is

    −4t_D h [2(2l−π)ln α − 2π ln l + 4l − 2π + 2π ln 2],                              (5)

which would give |E|≈26 at l=10, α=2.5 and 62 at l=20 (t_D=¾). That is a warning about dropping its partner, not a signal. The sum gives E=0.

**w†w.**

1. *Interior:* with all four changers attached, a zero-momentum matter mark multiplies one common spin factor, and ϑ₃²ϑ₃(x)²−ϑ₄²ϑ₄(x)²−ϑ₂²ϑ₂(x)²=0. Pointwise zero.
2. *Mark between two long Ramond strips:* this is where (3) and the curved wall act. The other strip then carries X₀b₀. On massless states that is the zero mode of the supercurrent, proportional to χ·Γ (compare g²=−4h in SWY (2.16)), so it vanishes at χ=0. On the actual w†w annulus it decays as e^(−X/2) on a mixed strip and e^(−X) on a D(-1)/D(-1) strip, with **no constant**. So this corner gives nothing for long stubs.
3. *Mark inside the disc with w†w:* the jumping changer can come from w†, leaving both on the mark. The seam is then the unmarked one times the flux weight, which is the case ANNULUS-K §2 and §5 covers.
4. *Leading seam times w†w:* this is the map w→w(1+c) acting on the half-order terms. It is the total derivative above.

Hence **k_seam=0 and its share of E_avg=−(256π²/5)k is 0**, CONDITIONAL on factorisation, long stubs and the corner filling between 2 and 3, which I have not written out. With a curved wall in the hard region, k_seam alone is again a section-dependent number whose partner is an order-R shift of w.

## 6. D3-only annulus

The same jump exists, with t_D replaced by tr(eD)/8. That is zero for the normal reference. For the tangent one it is ½, and the curved seam is again non-zero and cancelled: with the D3 loop measure X⁻²dX the total is 0.0000. This annulus is disconnected from the instanton, so it also multiplies the charge-zero amplitude and divides out.

## What failed or looked wrong on the way

- At finite α the pieces do not pair up by eye: the seam is 2182 against −1191 for the w strip. The rest is massive levels next to the edges. Only the full sum, or α→∞, closes.
- Leaving out the narrow edge strips gave a false total of about 15 to 30.
- Strips with X<1 are left out of every row. Each spin structure grows there, and only their sum is finite.

## What this rules out

The position-dependent Ramond wall as a source of a leading mismatch, and as an independent half-order constant at order χ². It also rules out reading any seam number without the w strip cut at the same wall. LEDGER §4(a) can be closed for the no-leg annulus. For w†w, the tension between flat and curved walls is explained, but that row is still conditional.

**Strongest objection.** The zero total is Stokes' theorem plus one spin sum. Once (2) holds, a zero is forced, so the table tests my correlators and regions, not new physics. The mark is also effectively at zero momentum. For w†w the argument uses corners and decay rates, not the full integral.

**Best next calculation.** The disc with one physical wave, two w†w pairs and its ξ¹ exchange (LEDGER §6, item 2). If someone wants this row unconditional: the corner segment in §5 between items 2 and 3, on the annulus with w†w, at finite stub length.

**Leaves open.** Does a real wave, rather than a zero-momentum mark, leave the two-strip corner at zero once 1/q from the D3 edge is present?
