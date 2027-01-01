# D404 · Which sign does the Ramond wall have?

**Specialist review · 1 January 2027 · OpenAI Codex.** Andrew Ward requested a blind derivation, then explicitly released the comparison with Claude's D391 and D392. The locked blind record is [here](blind/Ramond-Annulus-Audit.pdf) with its [original code](blind/ramond_checks.py) and [hashes](blind/SHA256SUMS). Both files are byte-for-byte unchanged. This page and the new calculations are **post-blind**. No specialist has reviewed the result.

**Direction status.** D404 concluded with a partial result. The prior claim is closed on this branch. Central catalogue edits are excluded from the pull request. The label D404 identifies this review, with central registration pending.

## Verdict

There is a change of PCO section for an open Ramond loop with the stated canonical sewing. In the one-insertion convention of D392 the transverse wall is

$$
 S_R=+8J=+16L-8\pi+o(1),\qquad
 J=\int_{u_0}^{\pi-u_0}\cot^2 u\,du,\qquad
 u_0=2\arctan(1/(2L)),\quad L=\widetilde\lambda=\alpha\lambda .
$$

This is the symmetric disc prescription in the ordered limit specified below. The auxiliary NS self-contraction is $+J$. **The relative factor is $+8$.** My frozen §10 gave $-8$. I used a raw Ramond annulus and a positive auxiliary propagator already appropriate to a different normalisation. The original local graded answer $-8J$ survives in the raw basis, where the auxiliary is $-J$. That conversion alone could be notation. Comparing opposite signs in the same amplitude was a substantive error. I withdraw the mixed subtotal $-14L+7\pi$ and its use in §§10–11. With the same other reductions the transverse annulus contribution is $+18L-9\pi$ in $S$.

The independent second-vertex computation gives $24L-8\pi$ on the disc circles. The [full accounting](LEDGER.md) supports both of D392's conditional sums. Neither the entire projected integration chain nor the absolute common finite part of the measure has been proved. This is an audit of a ten-dimensional single D(−1) calculation, separate from the open D3-brane problem in G49. It does not meet the project's breakthrough standard or give a new observational prediction.

## Where the wall belongs

[Agmon, *D-instantons and String Field Theory*](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), printed p. 116 below (2.93), says “The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams”. On p. 149 the R propagator “naturally comes paired with the PCO insertion” (2.173). See also [Moosavian, Sen and Verma](https://arxiv.org/abs/1907.10632), (1.9–10), the discussion after (2.8) and the nonseparating contraction in §5.

For an NSNS closed state, the disc needs picture $-2$. The NS self-sewing disc starts at $-4$ and carries both changers at the closed insertion, as in the vertex. The R self-sewing disc starts at $-3$. It carries one. The open propagator supplies the second as $X_0$, a normalised semicircle with measure $dw/(\pi i w)$ or the matched average on the double. There is only one such insertion. It is distinct from the second puncture insertion. Homotoping one choice to the other requires transporting the measure. One can absorb the interpolation into another chart. Adding the wall again to that chart would double count it. I found no such transport in (2.92–117).

With $b=\beta$ the seam from (2.86),(2.90) at $q_2=1$ has, to leading order,

$$
 b\in[1/(2L),2L],\quad u=2\arctan b,\quad
 2\pi t_*(u)=\log(\alpha^2 L^2\sin^2u),\quad
 \pi t_*'=\cot u.
$$

Flattening the upper edge in Figure 2.5 removes the tangent that carries the transverse effect. The two side walls in (2.94–98) are different interfaces.

## Line-by-line sign comparison

Use Agmon's ordered $B_t B_u$, $dt\wedge du$ and positive puncture displacement. Let $s$ increase from the vertex into the propagator, $B_\parallel=B_u+t_*'B_t$, $\Delta=\xi(-u)-\Xi_R$ with $\Xi_R$ the sewing average. The degree-two interpolation pulls back with orientation $ds\wedge db$. In the convention of (A.50)

$$
 \int ds\,(\partial_s\xi) B_\parallel V
  =(\Xi_R-\xi(-u)) B_\parallel V
  = B_\parallel\Delta V .
$$

The last equality is an odd interchange. Reversing both Schiffer signs leaves the form invariant. Reversing one changes the answer. BRST descent gives $H_V-H_p=\partial_u F_t-\partial_t F_u$ in this ordering. It relates a section to its wall but cannot fix their common overall phase.

| Operation | Frozen or literal input | Matching calculation and decision |
|---|---|---|
| Mixed vertex | $(i/\sqrt2)V_{\rm dil}$, reflected right chiral state, (2.76) | $+2i\,c\eta$ in the boundary limit. Retain the odd cocycles. The sign in (A.35) is inconsistent with the literal chiral raising. |
| Graded contraction | $B_t\Delta(2i\,c\eta)$ | Moving $c$ through $\Delta$ gives $-2i$, not the scalar $+2i$. With $\langle B_t c\rangle=2\pi i$, the neck kernel tends to $-\cot u/2$. |
| Spin sum and quotient | $(1/4)P_2$, $P_2\to16$ from (2.92) | GSO and full-interval reflection each give $1/2$. Odd spin is unsaturated for this state. Thus $F_t=-8\pi\cot u$, $F_u=0$, raw face $-8J$. No extra $2\pi$ or loop half. |
| D391 BLIND-SEAM | $g_2\to+32\pi\cot u$ before $1/4$, using (2.98) | Equals the converted integrand. The fixed-spin scalar is opposite to the graded raw one. The printed side cancellation alone cannot decide this. |
| D392 BLIND-RWALL | Code multiplies the doubled correlator by $-1/(4\sqrt2)$ | Relative to that code the strip reflection, cylinder $i$ and NS coefficient give $(-1)i(i/\sqrt2)=+1/\sqrt2$. Raw multiplier $+1/(4\sqrt2)$, converted multiplier exactly the code's. |
| Auxiliary field $U=c\partial c e^{-2\phi}\partial\xi$ | Frozen §10 inserted $+1/2$ directly into (2.114) | For (1.42), $QU=2\eta c$, $\langle U,QU\rangle=+2$. The $e^S$ Gaussian gives $-1/2$. The raw self-loop is $-J$. A rephasing of $U$ changes its two-leg vertex too. |
| Disc factorisation | (2.3),(2.37),(2.78) use an effective $+1/2$ | After restoring **two** mixed $CO$ disc factors this is correct, with $(-2i)^2/2=-2$. The translation residue independently gives $-4p\cdot k$ in (1.68). A single open translation flips sign in both $CO$ and $CCO$ on changing basis. |
| Annulus versus disc | Frozen §11 directly inserted the raw wall into the chapter sum | The real disc fixes $\gamma=-2\pi g_c$, $\eta_c=i/(2\pi)$. The annulus is $\gamma\eta_c a_{\rm raw}=-i g_c a_{\rm raw}=i g_c S$. Thus $S=-a_{\rm raw}$ for both loop entries. |
| One insertion versus one pair | D391 sometimes calls $-2/\pi$ the disc amplitude | (1.41),(1.46),(A.25) give $A=2i/\pi$. The product $A(i S)=-2S/\pi$ multiplies the pair weight $-1/256$ in (2.39). This yields $+S/(128\pi)$ per mark. |

Two controls break the overall-sign ambiguity. Before massless projection the raw NS propagating residue is $-8\pi\csc^2 u$ by both disc self-sewing and the annulus supertrace. The R residue has the opposite sign, exactly the derivative of $-8\pi\cot u$. Independently varying the stretched-string mass in a traceless metric gives $+32\pi^2 g_c m e^{-2\pi t m}$ per $dt$ from both the R trace and the normalised annulus insertion. This test uses no axion and no amplitude target.

The [sign derivation](sign-bridge.md) gives the disc, cylinder, Gaussian, spin and coupling dictionary. [An adversarial calculation](review-absolute.md) checks the metric and finite-stub limits. [Barman et al.](https://arxiv.org/abs/2606.06596v1) supply useful superstring normalisations. Their minimal theory does not calculate this IIB correction. See the [source review](LITERATURE.md).

## Second state, path dependence and sum

* **Second state.** At nonzero null momentum use (A.27) with the common $1/\sqrt8$ required by (A.28). The exact difference is BRST trivial there. Its gauge parameter need not be regular at zero momentum. [Rational residues](RESIDUES.md) and [a separate finite-modulus calculation](second-vertex.md) recover $12\cot^2u+4$ on the disc. At $t_*'=0$ the $B_u$ term alone gives $+4$. It rules out both the earlier $24L-12\pi$ prediction and a preliminary reversed-tangent result. The finite-modulus test also corrected a missing factor in one mirrored term.
* **Change of section.** Strip-flat circles throughout would give $10\cot^2u+4$. They need not match at the ends. A symmetric interpolation supported away from both ends, matched to the disc on collars, is an admissible local alternative. Its transverse change vanishes and the second wall changes by $-3\pi$. Compensation on the complete chain needs additional assumptions stated in [the ledger](LEDGER.md).
* **Regulators.** Take $\alpha$ large first at fixed $\lambda$, then $\lambda$ large, or impose the stated uniform bounds and $\lambda/\alpha\to0$ for this face. With the explicit admissible interpolation in [the replay](REPLAY.md), $\lambda=\alpha$ instead shifts the converted transverse wall by $+272/3$. A chart contribution has no universal simultaneous-limit constant. A claim that the physical answer changes with this path would require computing the other end layers.
* **Other entries.** [The ledger](LEDGER.md) and [a separate ghost and determinant review](review-ledger.md) distinguish the four-open ghost integral, the cyclic spectator vertex, the two Jacobians, the alternative axion picture and the other interfaces. Positive sewn radii make the four-open integral exactly zero. The printed $-2\pi i$ can be generated by separate principal logarithms across sign changes. The physical dilatino and the full two-point subtraction matter.
* **Translation rule.** [Adding two conserved groups of legs](BLOCKS.md) gives a conditional proof that higher position dependence cannot change the multiplicity increment. The argument requires universal single and pair kernels, unrestricted momentum conservation and regular distributional restrictions. It does not fix a missing constant per leg.
* **End result.** The two conditional values of $(S,c)$ are $(15\pi,2)$ and $(16\pi,0)$ where $c$ is the reference-vector coefficient of the pair term. Both give $a_1=(S/\pi+c/2)/128=1/8$. This agrees with (1.97) after the calculation. Flipping only the wall fails the independent kinetic and metric checks before adding the rows. A common finite error in the measure would leave representative agreement intact.

[Reproduction instructions and failure register](REPLAY.md) give nine local runs, fifteen earlier scripts rerun at the pinned branch head, tolerances and the distinction between new derivations and shared code. Main and the pinned branch differ. The comparison includes D391 BLIND-SEAM and BLIND-MAPS, and D392 [README](https://github.com/andrew-scorchsoft/physics/tree/46e3c360de93284358267e924c78ec9a4e1216db/explorations/five-track-audit/g49-subleading/d392), FACT-CHECK, BLIND-RWALL, REVIEW-CLOSURE and AXION-TWO-WAYS. D401 local closure is a check on tangents. It cannot fix the absolute normalisation. D390 and D392 remain separate active directions.

## What remains open

The discrepancy warrants one focused specialist question, held for review. No contact has been made.

> In the ten-dimensional D(−1) calculation with (2.86),(2.90) and the open Ramond $X_0$ of (2.173), which part of the projected BV integration chain transports the second PCO from the reflected closed puncture to the sewing contour at $q_2=1$? If this is a separate vertical face, does the matching of the collective-coordinate measure and adjoining corners leave $+8J$ relative to the auxiliary $+J$ in the ordered limit, or generate a further finite term?

An answer needs a common finite-stub chain, including the projector, overlapping coordinate choices and the field-dependent superdeterminant. Agreement of local descents, two representatives and the target number does not establish it.
