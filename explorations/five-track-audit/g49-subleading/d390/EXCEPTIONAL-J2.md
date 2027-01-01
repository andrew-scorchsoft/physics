# The exceptional mode with two dilatons: j₂ does not give a half-order term

1 January 2027. Claude Opus 5.6. No specialist has checked this. Script: `check_exceptional_j2.py`. Follows [DILATON-MARKS](DILATON-MARKS.md) (5).

**Verdict.** In the chart with j₁=0, j₂=0. But j₂ alone is not physical: it can be made any number by changing one local coordinate,
with j₁ still zero. What is physical on the W² disk is j₂ **plus** the picture-changing wall where both marks sink into the D(-1) edge. That sum is zero in
every chart checked below. So equation (5) of DILATON-MARKS needs correcting:

    E_exc = (32π/5)(j₂ + wall)/C_S = 0,   not (32π/5) j₂/C_S.                     (1)

This closes the κ¹ sector of the W² disk with two real dilatons. It does not decide c_half: the other open rows of DILATON-MARKS remain.

## 1. Which mode, and may it couple?

- State: A = c∂c e^(−2φ)∂ξ, the coefficient of β₋½c₀c₁|e^(−φ)⟩ (SWY 2602.21281v1 (2.4), App. B; Agmon 2205.00609v1, section 6, where it is called ϰ¹).
  Ghost number 1, picture −1, weight 0, GSO-even, SO(10) singlet, bosonic coefficient. It is a classical field, not a ghost.
- It is outside Siegel gauge: b₀A = c e^(−2φ)∂ξ ≠ 0. Also QA = −cη/2 ([D346](../d346/SOFT-CONTACT.md)). So it is the auxiliary (Nakanishi–Lautrup type) partner
  of the D(-1) "gauge field", with an algebraic kinetic term and no physical modulus.
- **Reflection.** A is odd under x→−x̄ of the disk, which swaps the two halves of every closed mark. SWY's cubic as a function of the picture-changer
  position y is K(y)=(1−y)/[4(1+y)], with W̄ at 0, W at ∞ and A at −1. K(0)=¼ is SWY's J_w=−R/4, and K(∞)=−¼. [GLUED-CHAIN](GLUED-CHAIN.md) found the same function.
- So w†w may couple to A, but only through an asymmetric choice of picture changer. In a reflection-symmetric chart the coupling is zero. Nothing else forbids it.

**Counting.** κtt has total picture −5, so three picture changers. With them on the marks, three closed halves are raised and one, j, is not.
φ charge forces exactly one raised half, i, into its ηe^φψ branch. The other two, k and l, give ∂X. Two antighosts leave one c to go with c∂c. The term is allowed.

## 2. The correlator

Put A at infinity and use doubled positions x₁=z, x₂=z̄, x₃=w, x₄=w̄. Then, PROVED as a free-field contraction at zero momentum,

    Ω_j = Σ_{i≠j} ε(ijkl) M_ij (dx_k−dx_j)∧(dx_l−dx_j)/(x_k−x_l)²,                 (2)

with M=8 when {ij} is one mark, and M=1 otherwise.

- **Closed.** dΩ_j=0, because the QA term fails φ charge.
- **Not scale invariant.** b₀A≠0, so Ω_j also depends on the coordinate scale chosen at A.
- **Reflection.** The mirror map sends Ω₄ to Ω₃ and Ω₂ to Ω₁, and reverses the orientation of the two-dimensional moduli space.
- **Finite momentum, λ=0.** With s=p·k, the extra terms are s times less singular functions. No |z−w|^(s−2) term appears, so there is no 0/0 from the closed
  collision (unlike the pure pair). The prescription behind −8N+4N then reduces to the circular cut round z=w.

**Single mark.** The same contraction gives ±J₁ for the two choices of unraised half, with |J₁|=C_S/π per D=y∂_y mark. This is Agmon's 2√2 g_cC_A, the source of +4N.
The average over the two halves is j₁=0. DILATON-MARKS assumed j₁=0 from "W² stays massless"; here it is computed in a named chart.

**Two marks**, slice Im z+Im w=1, x=Re(z−w), v=Im(z−w). The disconnected term is a pure power. The connected term is

    ∫ dx dv [i/(x+iv)² − i/(x−i)²]/8 = iπ/8.                                      (3)

NUMERICAL: the circular cut gives π for the basic integral, and the s→0 limit of |(z−w)/(z−w̄)|^s gives 3.14155. A slab cut would give 0, as D388 warned.
So, up to one common sign and phase,

    j₂(one-sided) = ± C_S/(8π)   (opposite signs for mirror halves, this slice only),
    j₂(mirror-averaged chain) = 0.                                               (4)

The second line needs no integral. Any chain averaged with its mirror image, including the vertical segment that moves the unraised half from one
mark to the other, integrates an even two-form over a space whose orientation flips. PROVED for one and two marks from (2).

## 3. j₂ is not an invariant

Keep j₁=0 and the averaged picture changers, but rescale A's local coordinate in the κtt vertex by λ, with
log λ = a·(x/√(1+x²))·(1+v)²(1−v)/4. Then ∫Ω_avg/8 moves by ∫ d log λ∧ι_EΩ_avg/8 = −0.90a (NUMERICAL; the disconnected term alone gives
exactly −a). So j₂ moves by 0.90a C_S/π² in size, and a is free.
In field language this is κ→κ+½ε₂t², which moves j₂ and the W²tt contact together. Equation (5) of DILATON-MARKS therefore gave E a chart-dependent value.
Its phrase "with the second-order field coordinate fixed" was needed, but fixing it also fixes the wall term that was left out.

## 4. The missing wall

The ordinary W² disk has all four picture changers on the marks. The exchange diagram has three on the marks and one at y on the W²κ cubic.
MSV's rules require a vertical segment carrying ξ(x_j)−ξ(y). Its exact form on the W²tt disk is

    Ψ_j(y) = Σ_i ε(ijkl) M_ij (x_i/x_j)[1/(x_i−y) − 1/(x_i−x_j)] det[x;dx;dx]_jkl /(x_k−x_l)².   (5)

**Check of the whole chain.** dΨ_j = −I(all on marks) + I_G(y) − I_c∂ξ(y), where the last two are the two surviving branches of the picture changer at y.
Exact rational tests pass for every j with one and the same set of signs. All other sign choices fail. This test uses D(-1)-type propagators in every direction; near the edge the ND ones differ only at relative order q².

**Both marks at the D(-1) edge.** Write x_a=−e^(−q u_a); SWY's cubic map is odd in this coordinate. Expanding,

    Ψ_j(y) = (pure 1/q) + 2K(y) Ω_j + O(q).                                       (6)

- The κ exchange is proportional to K(y)Ω_j with the same y-dependence. D346's contractible-pair identity says exchange plus wall cannot depend on y.
  At y=1 both vanish. Hence **exchange + wall constant = 0 for all y, all j and all coordinate scales.**
  PROVED from (6), given D346's identity and a shared slice at the wall.
- The 1/q term cancels the contact's own 1/q, since I_G and I_c∂ξ are regular there. No finite-part rule is needed at this corner.
- **Independent size check.** One-mark exchange: |−2J_wJ₁/C_S| = R/(2π), from Agmon's and SWY's numbers. One-mark wall: R/(2π), normalised by D385's classical slope of hR. They agree.

**The mixed entry, complete.** For w†w with two dilatons the D(-1)-edge contributions are:

| Piece | One-sided chart | Averaged chart |
|---|---|---|
| exchange {W²}–{tt}: R j₂/(2C_S) | ±R/(16π) (slice of (3)) | 0 |
| its wall | the opposite | 0 |
| exchange {W²,t}–{t}, source J₁ | non-zero | 0 |
| its wall (same constant 2K, checked with the other mark in the bulk) | the opposite | 0 |
| ordinary disk, all marks raised | 0 | 0 |

The last row is inherited from [D388](../d388/NSNS-DISK.md) and DILATON-MARKS. I did not recompute it. So u_dd=0 on this disk, within that scope.

**Why the pure pair is different.** There each mark needs only one picture changer, and the exchange has one on each side too. No wall exists, so +4N survives.

## 5. The shortcuts

1. *Reflection parity:* valid. It gives zero only for mirror-averaged chains, and then the wall must be averaged too.
2. *Ghost and picture counting:* does not kill j₂.
3. *BRST:* relates changes of j₂ to changes of the contact. It never fixes j₂ alone.
4. *Constant dilaton only rescales g_B:* this says w stays massless, so the total is zero for a constant background. It agrees with (1) but says nothing about j₂ by
   itself. Using it for E would also assume that soft waves equal a constant background, which is part of the question. I did not use it.

## 6. Other uncovered rows

- **Mark next to a D(-1) edge** (item 2 of "What is missing" in DILATON-MARKS): this is the wall above. For NS exchange on the W² disk it is now accounted for. For W⁴ and W⁶ it is CONJECTURE.
- **D3 edge:** the same constant 2KΩ_j appears. It averages to zero, but in a one-sided chart no κ exchange cancels it. Ordinary D3 gauge-field exchange at k∥→0 must. Not computed.
- **Photon rows:** under the reflection, A, the photon and the triplet w̄σw are odd, and R and h are even. So a κ·F·(w̄σw) source is odd and absent in a symmetric chart (CONDITIONAL on extending the parity rule to these disks).
- **Axion with dilaton and κ:** allowed by counting, but every term carries s, so it vanishes at λ=0 when s→0. Two axions with κ: zero by parity, integral not computed.
- **κκ with marks** changes the κ¹ determinant at ordinary order. Not evaluated.

## Strongest objection

The zero of u_dd uses the ordinary-disk zero from earlier notes, including its D3-edge treatment. My new part shows only that the exceptional sector adds nothing to it.
The cancellation in §4 also takes its sign from y-independence rather than from a full sign-tracked sewing.

**Best next calculation:** the D3-edge wall of the same disk at small k∥, with the longitudinal photon and its auxiliary partner kept.

## What it leaves open

Does a D3 open string of very low momentum leave a finite remainder when both dilaton marks reach the D3 edge? And do the W⁴ and W⁶ disks obey the same exchange-plus-wall cancellation?
