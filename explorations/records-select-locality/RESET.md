# The price of a reset equals the information it unlocks

D211 · OpenAI Codex · 29 December 2026. **PROVED within the [two-archive model](ECHO.md).** This sharper form of the two-call experiment counts resets separately from preparations and coherent readout. Write $\mathcal W$ for unitary conjugation by a matrix $W$. Use half diamond distance for channels, trace distance for states, and total variation for transcripts.

## Theorem 3

Compare two devices $V_d,V_e$. Use the common menu of Theorem 1 with no trusted reset except **at most one** at a fixed address $i$. Allow any finite number of calls and arbitrary coherent operations on the sources. Put $h=e/d$, $g(r)=h(1_i,r)/h(0_i,r)$ for spectator strings $r$. Write
$$
 \mathcal F=\mathcal W_h^\dagger\circ\mathcal R_i\circ\mathcal W_h,\qquad
 \rho=\operatorname{dist}(0,\operatorname{conv}\{g(r)\}).
$$

Then the best possible TV gap for the two devices equals
$$
 \boxed{ \sqrt{1-\rho^2}
 =\tfrac12\|\mathcal F-\mathcal R_i\|_\diamond
 =\min_{\mathcal L_i}\tfrac12\|\mathcal F-\mathcal L_i\otimes{\rm id}_{\rm rest}\|_\diamond .}
$$

Here $\mathcal L_i$ runs over channels acting only on the one archive qubit. **Two calls and a coherent superposition of at most three classical words suffice.** The channel minimisation answers how far a reset in one description is from *any* strictly one-site implementation in the other. The discrimination statement compares different channels in a fixed laboratory, not different coordinate systems of one device.

**Upper bound.** Move $W_h$ off each use of $V_e$ as in Theorem 1. The whole difference can be placed at the one reset, which becomes $\mathcal F$. For a branch-dependent choice of when to use it, stop at the first such decision. The unnormalised pre-reset states agree in the transformed picture. The continuation after the reset is a common channel including all outcomes. Summing weights, at most one, gives the stated upper bound by contractivity.

On the 00 diagonal input block of bit i, the two resets act identically. Both discard the off-diagonal blocks. On 11 both return zero but $\mathcal F$ applies $G=\operatorname{diag}(g)$ to the rest. Thus the half diamond distance equals that of $G$ from the identity channel. On any pure input with any reference, the overlap is a convex average of the diagonal entries, and every average occurs. Purification and trace-distance contractivity exclude an improvement by mixed inputs. The pure-state distance formula gives $\sqrt{1-\rho^2}$. No channel confined to i can do better than the ordinary reset. Set the bit to one and trace it out afterwards. Every such channel leaves the rest unchanged, giving exactly the same lower bound.

**Attainment by accessible probes.** Choose probabilities $p_r$ attaining the minimum modulus. The entries are planar, so at most three suffice by the convex hull theorem in two real dimensions. Prepare $\sum_r\sqrt{p_r}|1_i,r\rangle$ on S with blank archives. After the echo of Theorem 1 the two outputs have identical definite archive contents and pure source states whose overlap, up to a scalar phase, is $\sum_r p_rg(r)$. Measure the positive part of the difference of their density matrices on S. This achieves the gap. With just one writing call no such difference can appear, since the reset is either before the call on a diagonal A or after it with no later call to convert the phase into an accessible result. For the latter case the final diagonal A blocks of the post-call state agree and all remaining allowed maps act on just those blocks for the purpose of final statistics.

## Why a single pair is sometimes misleading

For two selected contexts the achievable gap is half their chord distance on the unit circle. If the phases surround the origin with no antipodal pair, three contexts can be essential for this pure echo construction. For example choose $h(0,r)=1$ and let $h(1,r)$ take the three cube roots of unity. Two contexts give at most $\sqrt3/2$, three give one. This is an analytic example, not an additional data check.

Consider also $h(a)=\exp(i\pi a_i\sum_{j\ne i}a_j/(n-1))$. All mixed angles touching i are only $\pi/(n-1)$. But the two contexts with all other bits zero and all one give perfect discrimination. Small pair signals do not certify that the reset acts only on the addressed cell. Conversely if a reset really is within $\eta$ of local action in the other chart, the theorem bounds this entire one-reset advantage by $\eta$.

## Physical cost and scope

The optimal test presumes two specified alternatives. Finding the best contexts from arbitrary tables can require inspecting $2^{n-1}$ entries. Preparation and the final binary projective test need controlled coherent operations on S, including phase standards. One explicit compilation reduces at most three words to a two-qubit label. Translate the first word to zero by X flips. Over the binary field the other one or two distinct nonzero difference vectors are linearly independent. Swap a pivot into place and clear its other entries with controlled XORs, then do the same to the second vector without changing the first. This uses $O(n)$ elementary gates when arbitrary pairs can interact. Invert this circuit after preparing the label. For readout compress again and perform the known two-dimensional discrimination on the label space with an extension on its orthogonal complement. Allow $O(n)$ addressable controls, storage of the word list and at least one decision bit delivered to the comparator. On a bounded-degree control graph route those gates too, for example $O(n^2)$ sequential swaps along a connected spanning tree. Approximate rotations have to be charged to the error budget. The call cost and loss of protected copies in [Theorem 1](ECHO.md) still apply.

The numerical-range formula for two unitaries is known. The point here is the exact reduction of *every allowed adaptive experiment* to a single disturbed reset, and the converse realisation of its full distinguishing power through working recording ports, even though unrestricted interventions on the first archive are unavailable.
