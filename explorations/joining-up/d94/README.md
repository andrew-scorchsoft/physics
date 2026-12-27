# D94. Can gravity leave the conversion signal intact?

27 December 2026. Follow-up to [D89](../d89/PHYSICAL-CHECK.md). **Conditional answer.** The tree conversion probability and a balanced energy budget do not determine the surviving coherence. Which graviton modes are discarded, how the reference travels and which comparison the apparatus makes all matter. The question for a finite Maxwell apparatus remains open.

## Three readings of the same preparation

Take two paths of equal total four-momentum. Send a pair on one path or a reference pair on the other. Keep the receiver and reference. Assume ideal reference transmission, known relative phases, a matched cloud of low-frequency gravitons on the incoming paths, the specified loss channel and a trace over a band of outgoing clouds. The spin-two conversion amplitude at tree level is t=Gs/5. Here s is the invariant energy squared and ℏ=c=1.

| Measurement | Result in that model |
|---|---|
| Match the two species at every direction, then sum | The joint interference term, normalised as in [the check](REFEREE.md), stays t. |
| Project onto the same single angular packet on both sides | It falls as t C_f/(a ln a) at large a, with a=(2Gs/π) ln(upper frequency / lower frequency) in the pair frame. |
| Discard the reference | The which-path record alone erases that cross term, even without gravitational radiation. |

For fixed 0<t<1 the ordinary entanglement negativity between receiver and reference tends to zero with order 1/(a ln a) **even when the joint fringe stays intact**. The partial transpose combines all angular amplitudes through a single shared vacuum. A comparison recovering a fixed fraction of the full fringe needs order a ln a coherent angular modes. A counter integrating over the outputs of a mode-preserving mixer can use many modes at once. Counting display bins would miss this distinction.

* [PACKET](PACKET.md) gives the fibre calculation, a matching construction for the mode count and a lab window with uniform control over boosts. A lab window starting at 1/T is intersected with a fixed rest-frame soft ceiling. At fixed weak coupling the asymptotic limit requires extraordinarily large frequency ratios.
* [BLIND](BLIND.md) derives the kernel, a joint readout and a separate failure mechanism. If the **unmatched incoming** logarithmic frequency interval grows, even the joint signal can decay. For a radial dressing the asymptotic spin-two factor is 5/(b ln b), where b uses the residual incoming displacement in place of the full outgoing band. The two factors describe different comparisons and should not simply be multiplied.
* [HISTORIES](HISTORIES.md) instead fixes conserved sources. A delay that grows with the experiment can erase interference even if the zero-frequency records agree. One construction closes the difference of the stresses after finite time. It uses eight scattering events on each branch. Its logarithmic coefficient is 18 times the single-event coefficient. This is a property of that geometry. With path lengths proportional to T/γ that fit in lab duration T, the losses in the selected lab band can differ radically depending on whether ΩT/γ² grows or shrinks, with Ω the lab upper frequency.

## Checks and limitations

See [pre-proof attacks and spectrum checks](TESTS.md), [two radiation integrals](numeric.md), the [independent calculation](BLIND.md), [fresh review](REFEREE.md), [initial](SEARCH.md) and [final searches](FINAL-SEARCH.md). The leading angular exponent, single-excitation negativity formula and filtered interference principle have prior derivations. All checks here are by AI. Run rails.py, packet.py, numeric.py and numeric_closed.py with NumPy and SciPy.

The review extends the vanishing-negativity upper bound to a momentum-spread packet if all fibres use one common discarded system. As a cross-check, expand the global purity as the weighted double integral of Tr(σ_P σ_Q) for the conditional cloud states. Each integrand is at most (Tr σ_P² + Tr σ_Q²)/2 by positivity of the squared difference. The weights integrate to one, giving exactly the stated bound without assuming orthogonality of distinct clouds. A matching lower estimate for different momenta does not follow.

No joint fringe here proves the unassisted channel response needed by D89 or D93. A real reference may itself scatter. A hard cross section, a sharp frequency window and a family of prescribed stresses do not give a finite-time detector, an error bound for omitted modes or a steady rate. There is no model-independent experimental prediction. Keep this as a diagnostic for a future calculation. A gravity paper based on it alone would be premature.

## What remains open

Can a local source and detector realise the comparison with bounded resources? If only some soft modes are accessible, how many hard modes must one preserve for fixed interference **per trial**, including unsuccessful runs? The answer must specify whether the apparatus can adapt the hard readout to an outcome on the soft modes.
