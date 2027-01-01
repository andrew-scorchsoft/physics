# The real-axion charge Ward at a fixed vacuum

1 January 2027. Task `axion`, done by Claude. No specialist or second agent has checked it. Script: `check_axion_ward.py`.

Sources opened: [SWY 2602.21281v1](https://arxiv.org/abs/2602.21281v1), [MSV 1907.10632v2](https://arxiv.org/abs/1907.10632v2), [Agmon et al. 2205.00609v1](https://arxiv.org/abs/2205.00609v1), [MZ 2506.00120v2](https://arxiv.org/abs/2506.00120v2). Builds on D389 RR-DUALIZATION, RR-LSZ, AXION-POLES, TAILS, COMMON-RAY, on D388 CONSTANT-AXION-LEDGER and POTENTIAL-FINAL, on D379 BOUNDARY, and on [D348 RR-DISK](../d348/RR-DISK.md).

> **After a hostile referee, same day ([REVIEW-AXION](../d391/REVIEW-AXION.md)).** The Ward stands, still CONDITIONAL. Changes to this page:
> equation (1) omits a boundary (Gauss flux) term, so "exactly {T}_D" needs decaying fluctuations or the usual LSZ rule. H1 is overstated: the
> constant shift moves only the free field. H2 is resolved for the axion: Agmon's ghost-measure factor leaves no non-derivative real-axion
> coupling in MSV, given regular overlaps. Convergence in H3 is proved for polynomial vertices by scaling. What remains of H3 is analyticity
> of the massive disks near q=h=0 and a uniform bound at h≳1, massive sums included. "J bounded" holds only after photon poles are removed.

## Verdict

**CONDITIONAL, on H1–H5 below.** At fixed smooth vacuum and generic fixed second momentum p, the amputated soft axion gives

    lim_{q→0} A(q; p, K_i) = 2πi k y A(p, K_i) + (external connection terms).

This is an identity at fixed g_B, so it includes relative order √g_B. No survivor was found. The only soft region that could give 1/q has coefficient zero. Nothing here fixes c_half: the Ward returns 2πi y times whatever A is.

The full microscopic Ward is **not proved**. H1 and H3 are real gaps.

## 1. The selection rule at finite q (PROVED for the action; H1 for the integral)

MSV's quantum action (5.1) contains the extra field Ψ̃ only in two kinetic terms and in the disk functional {{Ψ̃}}_D. They define the latter "exactly in the same way" as the classical one. Take any T with QT=0 and shift (Ψ,Ψ̃)→(Ψ+GT, Ψ̃+T). BPZ adjointness and [Q,G]=0 cancel every kinetic change, including the quadratic one:

    S[Ψ+GT,Ψ̃+T,O] − S[Ψ,Ψ̃,O] = {T}_D + V(Ψ+GT,O) − V(Ψ,O).          (1)

- **Constant shift.** GT₀=0, so (1) is the c-number 2πik δx. The charge is a selection rule: no other vertex sees T₀.
- **Physical wave.** The bounded RR-LSZ lift has QT_q=0 and GT_q=iq_M Φ^M, with Φ^M bounded. The same formula then gives

      A(q) = ⟨{T_q}_D⟩ + iq_M⟨J^M(q)⟩,   J^M = δV/δΨ on Φ^M.        (2)

Equation (2) is the match between the two sources. The first term is the special disk. The second is the derivative current d†Γ_Q. No y-dependent background family is used.

**The special disk.** RR-LSZ shows that gauge invariance leaves only P₋⁽⁰⁾ in {T_q}_D for an unfluxed D(−1). On shell q²=0, so its coefficient has no scalar to depend on and equals the constant charge. In Agmon (2.42)–(2.46) it is i√2 g_c C/π = √2κ·(2πi y), checked exactly. MSV add no annulus to this functional. Higher topologies see the axion only through the q_M J^M term.

**The translated phase.** Agmon (2.38)/(2.36) and (2.41)/(2.42) have the same ratio √2π q^μ. The ordinary field-strength vertices therefore rebuild e^{iq·X} around {T_q}_D. This is C(X)=C(0)+∫dC, not a second source.

## 2. Exactly where 1/q could appear

An inverse power needs a propagator carrying q that goes on shell as q→0.

1. **D(−1)–D(−1) and D(−1)–D3 strings cannot supply one.** They carry no continuous momentum: L₀ is h plus an oscillator level. Retained w, μ, χ are integrated, not propagated.
2. **Exceptional states cannot either.** The κ¹ propagator is the constant 1/(2C) (Agmon (6.8)). Agmon state that only the dilaton couples to κ¹; D348 found the same for the axion.
3. **One hard leg plus q.** The pole 1/(2P·q) multiplies an explicit q and gives a finite connection term. AXION-POLES shows at most one per tree.
4. **Soft regions.** Use D379's derivative counting: a brane vertex has d ≥ (number of open ends), a bulk vertex d ≥ 2. For a connected soft region with n_o open and n_c closed lines ending on the hard core,

       degree = 2N_o + 8N_c − 4V_b − 10V_B + Σd
              ≥ 4N_o^int + 8N_c^int + 3n_o + 8n_c − 4V_b − 8V_B.       (3)

   Every vertex after the root is reached by an edge that pays for it. So the degree is at least 3n_o+8n_c−4 when the root, or any other vertex, is on the brane, and at least 8n_c−8 otherwise. A closed edge onto the brane adds 4. PROVED as power counting; the script also enumerates small graphs.

| Region | Degree |
|---|---|
| **q → one D3 scalar → core** | **−1, the only possible 1/q** |
| q → one D3 photon → core | at least 0 |
| two D3 photons / two scalars | 4 / 2 |
| D3 closed tadpole dressing q | 4, plus analytic q∥² |
| q → closed line → hard leg, via a D3 tadpole | 3 |

**Coefficient of the 1/q term: zero.** At the disk it is proportional to tr(P q̸ Γ⁰¹²³Γ^M), which vanishes for all ten M, photon included (PROVED, also in D348). Beyond the disk, I use worldvolume parity of a flat D3, which takes x→−x. It forbids q_a x φ^a. Gauge invariance removes the photon term. That extension is H5.

The same trace shows that an axion couples to two massless D3 bosons only as F∧F.

## 3. Uniformity with the actual SWY weights

On COMMON-RAY's path the normal momenta are real, so |e^{iq·D}|=1 and

    |⟨e^{iq·D}−1⟩| ≤ |q_D|⟨|D|⟩,   ⟨|D|⟩ = 2π(16π³)^(−1/4) Γ(13/4)/(2M).

This mean is independent of g_B. In (2) the current already carries q, so it costs no moment. The phase costs one. D383's worst regular class (κ=2) allows two. Hence the first soft limit is dominated, with h→0 and large separation included, provided H3 holds. The dangerous pair of inverse quadratic factors does not occur in this single limit. Specialise p only afterwards; that step can use the remaining moment.

## 4. Absolutely normalised remainders

All are relative to 2πi y. All vanish with q. M²=√y/α′.

**(a) Position phase.** From SWY (3.12)–(3.13): −(4/15) q_D²/M².

**(b) Actual mixed w̄w axion disk.** D348 (4) gives −α′g_B q∥² w̄w/(8π). Independently, solving the axion wave equation in the D3 background gives −πq∥²/(M⁴D²). Averaging over χ at fixed W turns the second into the first **exactly, W by W**. This agreement fixes its sign and size by two methods. The average is −(8/5)q∥²/M².

On shell q∥²=−q_D², so (a)+(b) = **+(4/3) q_D²/M²**. This covers leading bosonic marks only, not fermion-marked or hard-photon corrections at that order. Away from q=0 it is not suppressed by g_B, so the order "soft first" matters.

**(c) Two-photon threshold.** SWY (3.7) fixes the D3 field emitted by the moduli. It is the small-instanton dipole A_μ = (α′g_B/π) W^c η̄^c_{μν}x^ν/x⁴, and the ADHM normalisation agrees. Its charge density is Ŵ²/(π²x⁸) outside the core. For any smooth core profile the total is a radial boundary term and vanishes. So the D3 field adds nothing to the charge at q=0, as (1) demands. Its leading nonanalytic term is

    −(Ŵ²/192)(q∥²)² log q∥²  →  **−(7π/24)(q∥²/M²)² log(q∥²/M²)**.

The coefficient was checked by analytic continuation and by a direct Hankel transform. It is an actual infrared effect, suppressed by q⁴. Gaugino pairs are bounded by (3), not computed.

**(d) Half-order.** A bounded mark of relative size √g_B changes (a) by O(√g_B q_D²/M²). For the illustrative mark g_B w̄w the connected coefficient is π(256−75π)/75 ≈ 0.854. No half-order constant survives.

## 5. The connection, tested on actual string disks

For a further scalar the Ward predicts connected values 2πy for axion–axion and 2πi y for axion–dilaton (D=y∂_y). In canonical normalisation, with Agmon's δτ₂=−d, these are 4πκ²y and −4πiκ²y.

Agmon (2.56) and (2.62) give 4g_c²C I(p·q) and the same with −i. That phase is not printed in (2.62), but (2.66) requires it. Here 4g_c²C=4πκ²y and I(0)=1. So both agree, sign and size included, with remainder −α′p·q[log 4+…]. The transverse term in (2.62) vanishes as the axion momentum goes to zero.

The dilaton–dilaton value −4πκ²y needs the κ¹ exchange; the axion values do not. This tests (1)–(2) on the pure D(−1), exceptional sector included.

For photons, the WZ attachment gives −iσ/2 per leg and cancels for −−++ (RR-LSZ, AXION-POLES). D(−1)/D3 therefore inherits

    A_aa = (2πiky)²F − A_d,     A_(a|d) = 2πiky A_d + 2πiky F.

These are the inputs DUAL-CUT needs for E_avg, now conditional on H1–H5 instead of an assumed Ward.

## 6. Hypotheses and what is still missing

- **H1, integration cycle. GAP.** One cycle for the gauge-fixed mixed theory, with the special treatment of ξ¹, must be preserved by the closed-field shift (1). MSV construct the action, not this cycle.
- **H2, collective position.** Exchanging the open mode for X must hold beyond leading order. SWY footnote 4 claims (2.11) only at leading order. By (1), any Jacobian must be blind to a constant axion. Agmon (C.2) writes a nonderivative coupling gYδτ(x), which seems to include one. I did not reconcile these. Its relative order is g_B, not √g_B.
- **H3, regular core. GAP.** After removing the lines of §2, the full core and its massive sums must be continuous at q=0 and integrable with one extra |D|. This is shown for the SWY weights, the D348 disk and D383's marked class. It is not shown for every retained-mode vertex with four hard photons.
- **H4, soft theory.** Ordinary massless spectrum, D379 derivative counting, generic momenta, ordinary treatment of external legs.
- **H5, D3 parity** beyond the disk, as used in §2.

**What this rules out, under H4–H5:** a 1/q enhancement from 0d modes, κ¹, D3 conversion, closed tadpoles or soft loops. D388's directional bridge q_N²/q² is an off-shell virtual line. Here its external counterpart is (b), which vanishes.

**Strongest objection.** Equation (1) is exact, but turning it into an S-matrix statement uses H1. The bound uses H3. A core containing a hidden nonlocal piece, like RR-DUALIZATION's Γ=(W,K⁻¹d†Q), would evade the argument. Section 2 excludes it only for ordinary massless lines.

**Next calculation.** Evaluate the one-axion, one-photon, w̄w disk at finite h, off shell in h, with its κ¹ and massive seams. Check that it is q_M J^M with J integrable as h→0. That is the smallest actual vertex testing H3 with a hard photon present.
