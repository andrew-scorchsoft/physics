# D391: hostile audit of the source and dilaton algebra

1 January 2027. Claude Opus 5.6. Stage 1 was written before any d388 or d389 file was opened. Caveat on blindness: `tools/related.py` printed
one-line summaries of R1192 and R1183 first, so the *expected* dilaton answer was not secret. Stage 1 was
later shortened in wording only; no equation changed. The derivations use only the three papers.

## Stage 1. Blind derivation

Notation: P = P_-^(0), R = P_+^(2), Q = Q^(1), D = dd† + d†d = -∂², (A,B) the form inner product, MZ sign and normalisation (D.6). Sources:
J for Q, j for P, K for R.

### 1. Linear exchange (PROVED, elementary)

S = ½(dP,dP) - ½(d†R,d†R) - (Q, dP+d†R) + (Q,J) + (P,j) + (R,K).

Equations: d†dP - d†Q + j = 0; dd†R + dQ = K; dP + d†R = J. Hence d†j = 0 (empty for rank 0), dK = 0, P = D⁻¹d†J, R = D⁻¹dJ. So

S = (d†J, D⁻¹d†J) - ½(J,J) + (d†J, D⁻¹j) + (dJ, D⁻¹K)
  = (d†J+½j, D⁻¹(d†J+½j)) - ¼(j,D⁻¹j) - ½(J,J),   for K = 0.

First term: positive norm. Second: negative norm. **The analytic term is -½(J,J).** The j² exchange is +¼-¼ = 0 exactly, not only at the pole.
With K = dK̃ add (J,K̃) and replace j by j - d†K̃ in both squares.

MZ (D.14) and (D.17) print -½(J,J); (D.18) prints +½(J,J). Completing the square does not touch that term, so (D.18) has a **printed sign
error**. Numbers, with d the real matrix p∧: p=(1,2), J=(3,4), K=0, j=6 give d†J=11, D=5 and S = 121/5 - 25/2 + 66/5 = 24.9, against 49.9 from
(D.18) as printed. Both its pole terms are right, and MZ say regular terms have no effect, so their counting of states is unaffected.

### 2. Arbitrary Γ[Q,Φ] and j(Φ), K(Φ) (PROVED as Gaussian algebra on non-zero modes)

Integrate P and R exactly at fixed Q, Φ, then set Q = q + dD⁻¹j(Φ) + d†D⁻¹K(Φ). Result:

S = -½(q,(Π_L-Π_T)q) + Γ[q + dD⁻¹j + d†D⁻¹K, Φ] + S_Φ,   Π_L = dD⁻¹d†, Π_T = d†D⁻¹d.

- The j² and K² terms cancel identically, for field-dependent j and K. The shift has unit Jacobian at fixed Φ. j acts only as a shift of the
  argument of Γ.
- <qq> = Π_L - Π_T = 2Π_L - 1: a pole plus a contact -1, the origin of -½(J,J).
- Adding a source-free solution (P0,R0,Q0=dα) changes S by (α,d†Γ_Q) + (P0,j) + (R0,K) at first order. The free extra field is
  G = dP - d†R - Q, with d†G = -j, dG = -K. The physical external state has G=0, so P0 = α/2 and d†R0 = -dα/2. The response is
  **½(α, j + 2d†Γ_Q - d†K̃)**, Γ_Q at the shifted Q.
- The second response adds one contact, (dα₁,Γ_QQ dα₂), and products of first responses. j gives none, as it does not depend on Q.

Hypotheses: D invertible on the modes used; no harmonic part (a constant P0 demands ∫j=0 on a compact space; a harmonic Q has no kinetic term);
(Π_L-Π_T)⁻¹+Γ_QQ invertible about the saddle; P and R contours rotated, since ±½ signs make the integral formal; j, K independent of P, R, Q;
sources regular enough to drop surface terms. Interior pinches p²=0 are not covered.

### 3. Bounded null lift (PROVED)

For α = e^{ipx}, p²=0, and a fixed n with p·n≠0:

P0 = ½e^{ipx}, Q0 = ip e^{ipx}, R0 = -½ (p∧n)/(p·n) e^{ipx}.

With (d†R)_ν = -∂^μR_μν: d†R0 = -½ ip e^{ipx} = -dP0. R0 has degree zero in p: it is bounded as p→0 along a ray, but its limit -½ p̂∧n/(p̂·n)
depends on the ray and on n. Changing n is a d† gauge change at p≠0, and is *not* one at p=0. So p=0 gives P0=½, Q0=0 and a constant rank-two
mode. Duality (MZ dualities): *P_+^(2) = P_-^(8), *P_-^(0) = -P_+^(10). The rank-eight companion is therefore *R0, equally finite.
A closed special source K sees R0 by (R0,K) = -½(dα,K̃), which vanishes with p if K̃ is regular. If K has no regular K̃, it need not.

### 4. Agmon disks (algebra PROVED from printed entries)

Let a = g_c²C = πκ²τ2 (from (2.43)-(2.46)); λ = ℓ_p·k + ℓ_k·p. In the soft limit I→1 and (e_p kk+e_k pp)/(√2 p·k) = -λ/2.

| object | value |
|---|---|
| A_2 one real dilaton | √2 g_c C/π = 2√2 π κ τ2 |
| A_22 integrated, (2.65) | -4a(I+1+λ/2) → -8a - 2aλ |
| κ¹ exchange, real dilatons | (2√2 g_c C)²/(2C) = +4a |
| A_22 connected | **-4a - 2aλ = -4πκ²τ2 (1+λ/2)** |

(6.9) is the δτδτ version: (i/√2)²·4a = -2a = -2πκ²τ2, as printed. At y=τ2, weight e^{-2πy}, D=y d/dy at fixed κ: A_2 = -√2κ·D(-2πy), so the mark is
-√2κD, and the pair should be 2κ²D²(-2πy) = -4πκ²y. It is, at λ=0, **only with κ¹**. Cross-check not used above: all three soft pairs equal
2κ²y² times the SL(2,R) covariant Hessian of 2πiτ: A_11=+4a, A_22=-4a, A_12=∓4ia. They sum to (6.10)'s 4·2a.

Two printed slips, neither affecting (6.10) or A_0: (2.62) needs a factor -i to reproduce (2.66), and the ½(ℓ·p+ℓ·p) in (6.12) should be 1×, by (2.80).
Scope: λ is a reference choice whose sum over the full process is fixed by momentum conservation.
Terms linear in the number of marks also get the ζ², φ, θ corrections of App. C.

## Stage 2. Line-by-line comparison with d389

| d389 claim | audit |
|---|---|
| RR-LSZ: lift, inversion, -½(J,J), (D.18) typo, kernel 2QQᵀ/Q²-1, connection | agree, factor for factor |
| RR-DUALIZATION action in Q, C, R; cancellation; amputated j+2d†Γ_Q; j-d†e | agree (2C is my α) |
| Two hostile boundaries: -2πiδ(K); Γ=(W,K⁻¹d†Q) | agree |
| Closed fusion -2a C0, x_UV=0, φ_UV=1, y_UV=0 | agree, by sewing H Q and adding H Q in MZ (6.25) |
| DILATON -8N+4N=-4N, mark -1/(√2κ), dd=d=-2πy; compact cuts +N | agree |
| DILATON R_d, C_d identity; picture and seam counts; moments | agree |
| DUAL-CUT heat identity, ∓Q₁√y/2, erfc ratio; H_aa, H_dd, H_ad | agree; ratio rechecked by quadrature |

Not audited: the Schiffer-form sign -h_i d log a_i, and the D386 annulus conventions.

**Disagreements, all of scope.**

1. **RR-DUALIZATION assigns to MSV a j(Φ)u that MSV does not have.** In MSV (1.13) the special term {Ψ̃}_D is one fixed linear disk functional, with no open or closed
   insertions; all Φ dependence is in the vertices built from Ψ, so in Q. D388's CONSTANT-AXION-LEDGER says this correctly. Write j(Φ)=j0+d†M(Φ).
   MSV has j0 special and ½(Q,M) in Γ. The response j+2d†Γ_Q is the same. The actions are **not**: with s=j0+d†M they differ by
   ¼[(s,D⁻¹s)-(j0,D⁻¹j0)] - ⅛(M,M) - ½(J,M) for linear J (PROVED, numerical check). The first term is real axion exchange, and the promoted form drops it
   unless it is put back in Γ. It vanishes for rigid translation of one D(-1), |e^{iqx}|²=1. It does not vanish between a D(-1) and F∧F on the D3.
2. RR-DUALIZATION suggests that flux might turn on the rank-two source of this line. It cannot (Stage 3, row 4).
3. DILATON uses mutual screens, λ=0. In another gauge the pure pair has -2aλ, which is of order y after normalisation. Dropping it is safe only if the
   same references are used in every other diagram. On a D3 transverse momentum is not conserved, so Agmon's sum over pairs does not fix it.

## Averaged dilaton reduction (PROVED algebra, CONDITIONAL on the axion Ward)

With U=A+iD, V=A-iD and covariant marks, the two orders are A_aa+A_dd ± i(A_{d|a}-A_{a|d}), and both targets are y²(F_xx+F_yy). If
A_aa=y²F_xx-A_d, the average is **E_avg=[Q₁√y] (A_dd-A_d-y²F_yy)**. This needs both orders to hold, and the connection pole to carry the actual A_d.
The R_d, C_d identity is exact.

**Warning found here.** Let f=1+c/√y, r=[Q₁/√y]R_d, C=[Q₁√y] (C_d-R_d). Then E=-4πr-2πc+C. D379's own relation E=-2πc turns this into C=4πr, with c
cancelled. So the raw marks r and C only test D379. They give c_half only if evaluated as *deficits* from Q₁Df, or if the single-mark Ward r=-c/2 is
shown separately; then c=-C/(2π).

## Stage 3. Attempts to break "amputated response = j + 2d†Γ_Q"

| Structure | Allowed? | Effect |
|---|---|---|
| 1. Special source depending on 0d modes or open strings | No: MSV (1.13). It would also spoil the decoupling of Ψ̃ after (1.22)-(1.23). A chosen modulus can label a new boundary state, with its own field redefinition | Response unchanged; exchange changes as in disagreement 1 |
| 2. Mixed D(-1)/D3 disk, one RR leg, ≥2 boundary-changing legs | Yes, as ordinary Γ[Q^(1),Q^(3),Q^(5),Φ]. Never special | None. It is inside d†Γ_Q |
| 3. Closed special source K=dK̃ on P_+^(2) | Allowed by MZ (D.6)-(D.7) if dK=0 | Response becomes j+2d†Γ_Q-d†K̃; analytic extra (J,K̃) |
| 4. C_2∧F on the D3 | Yes, on **P_-^(2)**, in the Q^(3) line. Its source ⋆₄F δ_⊥ obeys d†=0, but q_⊥∧⋆₄F≠0, so it cannot be K | No direct change. Enters through Γ=-½(Q^(1)∧b,Q^(3)) of MZ (5.1) |
| 5. C_0 F∧F, constant background F0 in the boundary state | Yes: special j_F supported at q_∥=0 | Same formula with j=j_{D(-1)}+j_F |
| 6. C_0 F∧F, fluctuating F in Ψ^o | Yes: Γ contains (Q^(1),M), d†M ∝ F∧F δ_⊥ | Same formula. Using both 5 and 6 for one flux double counts |
| 7. Zero or harmonic modes | P0 constant: exact shift ∫j, the charge. R0 constant: couples only to K. Harmonic Q: outside the theorem | The algebra says nothing about matching p→0 to p=0 |
| 8. κ¹ with q-dependent overlap | Yes: part of Φ. No κ¹-axion overlap on the pure disk, Agmon below (6.4) | None if the overlap is regular; a 1/q overlap would survive |
| 9. Ghost-measure factor 1+g_sYδτ(x), Agmon App. C.1 | Agmon include it, with the axion in δτ | **Not reproduced** by (1.13) with regular overlaps, which see only dα. Unresolved |
| 10. NSNS linear source | MSV §1 comment 3: may be moved into Γ; RR may not | None on the axion line |

Row 4 is PROVED from MZ's closure condition. In rows 5 and 6, with f=F∧F: 2d†Γ_Q is a momentum times a Chern-Simons current, and that product need not vanish as
q→0. It survives when ∫f≠0 (instanton number) or when the current has a soft pole. Plane-wave photons give such a pole: -i or +i on each active leg, and
D379's zero is a cancellation over the balanced helicities, not a zero of each term. For a smooth abelian F on R⁴ decaying faster than r⁻², A∧F=o(r⁻³)
and ∫f=0. This does not cover nonabelian or small-instanton flux.

Analytic terms: the second axion response is the product of first responses plus (dα₁,Γ_QQ dα₂). j, j_F and K only
shift the argument of Γ. The regular -1 in 2Π_L-1 must be kept in every internal Q line.

## Verdict

The d389 algebra survives: no wrong sign or factor was found. **CONDITIONAL**, on invertible common kernels and matched contours. What it does not
give is the axion Ward. That still needs the soft limit of d†Γ_Q including rows 6, 8 and 9, and no value of E or c_half follows.
Strongest objection to this audit: it is massless and formal. The massive string fields, the actual integration cycle and the D(-1)/D3 vertices are not touched.

Best next calculation: the mixed disk with one RR axion and the exceptional modes (ζ² with its spectator, κ¹), using MSV-literal vertices, to
decide whether a non-derivative axion coupling survives. That settles row 9.

`check_source_audit.py` passes (one process, about a second). No specialist has checked this.
