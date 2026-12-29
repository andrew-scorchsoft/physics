# D211 | Adversarial check on locality, controls and causal tests

29 December 2026 · OpenAI Codex · independent algebra and counterexamples only. No numerical tests, no priority claim. This is working material for the lead.

The reconstruction question turns on which suppliers may count as independent local writers and readers. My kill tests were covariance of the whole experiment, an unused subspace, inequivalent prices, and a control schedule that synthesises a hidden reference. The proposed example survives with a precise qualification. What varies is the quantum influence of **completed local matrix algebras**. The fixed instruments alone have a single operational law. The two-call distinction below concerns a different inverse problem with fixed hardware axes and alternative channel operators.

## One copying operation, many choices of local algebra

Write \(U|s,a,b\rangle=|s,a\oplus s,b\oplus s\rangle\). For a diagonal unitary \(D\) use the algebras \(D\mathcal A_iD^\dagger\) on the fixed physical Hilbert space. Coordinates in that description give \(D^\dagger U D\). The one-bit pointer projectors, every basis string as a ray, and every product of pointer projectors stay unchanged. In particular a source state on a joint blank archive, including one entangled with a reference, is fixed by either twist below. All sources and both archives participate in the copy.

* Pick exactly one orientation per edge of a simple graph and put \(D=\prod_{i\to j}CZ(a_i,s_j)\). The phase difference is \(\sum_{i\to j}s_i s_j\) over bits modulo two. Consequently \(D^\dagger U D=U\prod_{ij\in E}CZ(s_i,s_j)\). Both orientations on the same edge cancel. The resulting block influence is reciprocal. This proves no freedom to choose arbitrary directed graphs.
* Prefer \(D=\prod_{ij\in E}CZ(a_i,a_j)\) if source instruments must be local on **all** physical states. This commutes with every source and B operation. Each edge contributes \(s_i s_j+s_i a_j+s_j a_i\) to the phase difference. On blank archives both constructions give exactly the same source graph phase followed by the copier.

For either construction a sender \(i\) chooses \(s_i=0,1\), the receiver \(j\) prepares \(s_j=+\), and the other sources and both archives are zero. Receiver \(j\) gets the two orthogonal states \((|000\rangle\pm|111\rangle)/\sqrt2\) if \(ij\in E\). A local chart measurement of \(X_{s_j}X_{a_j}X_{b_j}\) distinguishes them. All three bits are required for this particular coherent readout. Tracing out either perfectly distinguishing unused record removes the sign. In the A-only twist the physical meter is the product of that triple and \(\prod_{k\sim j}Z_{a_k}\). That meter belongs to a different physical instrument for different neighbourhoods. It cannot be counted as a common fixed diary comparison. No extra response appears at any fixed physical detector merely from changing the chart.

There is no edge for a non-neighbour even at unrestricted inputs. The final copier is a product of within-block gates. Every cross phase commutes with every other one, so in the backwards evolution of a receiver observable all phases disjoint from that receiver cancel. The evolved support is contained in its closed neighbourhood. This excludes a response to replacing a remote input independently of the rest. The witness is on the active blank-input code itself, so the effect does not come solely from assigning unused levels to other blocks.

A symmetry of the full physical experiment that maps one list of block factors onto another necessarily preserves these influence tests up to the corresponding permutation. This follows by transporting both preparations and receiver observables along that symmetry, using covariance of the fixed unitary channel. In particular any unitary intertwiner must preserve \(U\) up to global phase. Hence graphs differing with labels fixed, or non-isomorphic graphs if the blocks can be permuted, cannot be related in that way. For individual qubits, fixed labelled Z readouts fix the corresponding factors under any label-preserving map of TPSs. If relabellings are allowed the labelled copy relation groups the source and its two targets. Distinguish this from quotienting all *behaviourally* equivalent descriptions on the restricted test set. Under that quotient there is only one equivalence class here. The transcript of every fixed physical procedure is the same even with extra probes when every physical probe is transformed consistently into coordinates.

## Controls, costs and product requirements

The A-only twist gives the cleanest ledger. Any \(A\)-diagonal Kraus operator \(\sum_a|a\rangle\langle a|\otimes K_a\) commutes with it. Arbitrary S and B operations are covered. Preparation of a basis word as a fresh whole input does not certify a unary operation on a subsystem embedded in an arbitrary coherent joint state. A reset or bit replacement on one A wire is a useful counterexample. Its nontrivial Kraus branch acquires neighbour phases. Conditioning on a measured value does not remove those phases from an unmeasured coherent neighbour.

For the A-only graph twist, the physical unary \(X_{a_i}\) has chart support exactly \(\{a_i\}\cup\{a_k:k\sim i\}\), with one X and a Z on each neighbour. Unary S and B toggles remain unary. The minimum number of addressed qubits is \(1+\deg i\). This is a support cost. The product of Pauli gates needs no entangling operation and can be parallelised if the schedule is supplied everywhere. If a fresh local decision triggers the pulse, charge for distributing that decision. In the oriented twist the A-toggle pays one plus outdegree, the S-toggle one plus indegree. A pointer-only specification of a toggle cannot certify the transverse action on the rest of the Hilbert space.

For a hard support ceiling on controls, choose bounded-degree graphs. For uniform prices per addressed toggle, compare non-isomorphic regular graphs of the same degree \(d\) and order. The A-only chart circuit admits \(2n+nd\) two-qubit gates by implementing the two twist layers and two copier layers. Each twist needs at most \(2d-1\) rounds for \(d\ge1\), by greedily colouring edges that meet one of at most \(2d-2\) previously coloured neighbours. These are common upper bounds, not minimal circuit costs or evidence that long-range couplings are physically free. A hardware graph, specific communication lengths or a shortest-description criterion can distinguish the candidates by adding a premise. Arbitrary dense graphs do not meet a fixed degree or bounded-depth few-body cap.

If a candidate must realise the calibrated physical \(X_{a_i}\) by a genuinely unary channel, any incident edge fails. A neighbouring \(|+\rangle\) becomes \(|-\rangle\) under the dressed pulse and is untouched by any unary channel on \(i\). The half-diamond distance to such a channel is one. A trusted local reset has the same obstruction with the resetting bit initially one. Merely knowing that the pulse flips a Z result has no such force. A physical QND reading of Z followed by relabelling the classical outcome is cheaper and weaker.

More generally a fixed complete family of labelled single-qubit pointer projectors of joint rank one leaves diagonal phases as the remaining freedom in a compatible qubit TPS, up to per-qubit basis conventions. Indeed an identifying unitary can align the local eigenbases and must then preserve each joint eigenline. Requiring a supplied transverse X to be unary means the ratio of the diagonal entries on an X-flip is independent of the other bits, as seen from its off-diagonal matrix element. Strip out that single-qubit phase and iterate. In the A-only family, anchoring all but one A qubit suffices to remove the entangling freedom and two unanchored sites suffice for a residual CZ. With general twists this threshold depends on which factors were assumed anchored initially. For instance if two B targets remain free a B-only twist still works. A local reference is an additional assumption on candidate algebras.

Conditional on a classical word, all written pointer states are products. With independent classical inputs the dephased joint state even factors by blocks. Arbitrary pure product source states on blanks are allowed. Requiring the *coherent* unmeasured output to remain a product across blocks for all such inputs is much stronger. Taking \(+,+\) on an edge and zero elsewhere produces Schmidt coefficients \(1/\sqrt2,1/\sqrt2\) across that cut, even after the within-block copy. Its overlap squared with a product is at most one half. For arbitrary diagonal A phases, product output on the uniform coherent source already forces the phases to be a product of single-site phases by comparing the nonzero amplitudes on the local code basis. Product constraints on the occupied code cannot exclude purely off-code changes. For example the phase \((-1)^{(a_i\oplus b_i)a_j}\) fixes both blank and written codes, yet the conjugated copier acquires \((-1)^{(a_i\oplus b_i)s_j}\). A claim concerning occupied-support influence must discard this weaker example.

## Fixed qubits, alternative channels and the reset test

Now use different physical operators \(V_d=W_d U W_d^\dagger\) on fixed qubits, with \(W_d|a\rangle=d(a)|a\rangle\), \(|d(a)|=1\). This convention conjugates the coordinate twist if needed. The initial A blank is invariant as a density operator. Every allowed intermediate Kraus operator that is block diagonal in A commutes with \(W_d\). This includes arbitrary coherent operations on S, B and external quantum memory. On each history the successive \(W_d^\dagger W_d\) factors cancel. The final \(W_d\) is invisible to a trace over A or to an A-diagonal effect. Thus even the subnormalised states on the other systems for each instrument history agree. Adaptive classical policies preserve the equality branch by branch. This does not imply identical channels with a coherent A output. A reset of an individual A bit is usually outside the commuting class.

For a context \(r\) fixing all other A positions define the mixed square

\[
 c_{ij}(r)=d(11r)d(00r)\overline{d(10r)d(01r)}.
\]

The first two displayed positions denote \(i,j\). Prepare the coherent pair of source words \(y=10r\) and \(y^j=11r\) with both archives blank. Each branch \(z\) becomes \(|z,z,z\rangle\) times \(d(z)/d(0)\). Reset \(A_i\) to zero, leaving its environment in the same state for both branches because the old value is one. After the second call the branch is

\[
 |z,e_i,0\rangle\,\frac{d(z)d(e_i)}{d(0)d(z\oplus e_i)}.
\]

The relative phase on \(S_j\) is precisely \(c_{ij}(r)\). Its X and Y expectations are the real and imaginary parts. The optimal contrast between two proposed phases is half their chord length. This test consumes two coherent calls, one trusted A reset and achievable source preparation and final readout. The final source probe suffices. The reset turns the second call into an interference experiment. Without the reset \(V_d^2=I\).

**Exact ambiguity with resets on a fixed set T.** Two phase functions \(d,d'\) agree on every such transcript if and only if

\[
 h(a)=d'(a)/d(a)=h_0(a_{T^c})\prod_{i\in T}e^{\mathrm i\phi_i a_i}.
\]

Necessity follows by applying the two-call test for every \(i\in T\), \(j\ne i\) and context. All mixed squares of the ratio touching T are then one. The difference ratio \(h(1_i,r)/h(0_i,r)\) is unchanged under flipping any other bit, hence constant. Factoring the constants yields the formula. For sufficiency the residual unitary separates on each resettable bit, so a reset to zero is covariant as a channel. The block-diagonal instruments commute, and the same telescoping argument applies to superoperators branch by branch. Thus \(n-1\) **fixed available** reset ports suffice for the whole influence graph and are necessary in the worst case. A CZ on two inaccessible bits is otherwise undetectable. This counts ports, without bounding the number of contexts required for a general phase table. This does not distinguish two TPSs of one physical experiment.

## Exact one-use contrast of the full block channel

Fix distinct blocks \(i,j\) and put \(\alpha=\max_r|\operatorname{Arg} c_{ij}(r)|\in[0,\pi]\). Use half the trace norm on the receiver output, optimised over two independent replacements of the sender and an identical arbitrary state of all the other blocks in the two arms. Arbitrary joint measurements within the receiving block are allowed. Then

\[
 C_{i\to j}=\sin(\min\{\alpha,\pi/2\}).
\]

**Upper bound.** Strip the final within-block permutation U and change the input basis within each block to \(p=a\oplus s, q=a, b=b\). The resulting diagonal phase is \(d(p)\overline{d(q)}\). When all but block \(j\) are traced, off-diagonal terms in the other blocks vanish. The sender's independent replacement becomes a probability distribution over its two bits \((p_i,q_i)\). The remaining outside strings induce an identical ensemble of subnormalised receiver states in both arms, even if the receivers were correlated with those strings. By convexity, couple the two sender distributions and bound by the largest distance for deterministic replacement pairs, a fixed outside context and a pure receiver input. A retained reference can be included in that pure state.

Up to scalar phase the relative unitary of the two arms on the receiver has eigenvalues

\[
 1,\ e^{\mathrm i u},\ e^{\mathrm i v},\ e^{\mathrm i(u+v)},\qquad |u|,|v|\le\alpha.
\]

Indeed changing the sender bit on each copy contributes either zero or the signed mixed square angle in its own context. For \(\alpha\le\pi/2\), rotating by \(-(u+v)/2\) puts every eigenvalue within angle \(\alpha\) of one, so the pure-output overlap has modulus at least \(\cos\alpha\). The trace distance is at most \(\sin\alpha\). For larger angles use the unit upper bound.

**Attainment.** Choose \(p=q\) outside \(j\) with a context achieving \(\alpha\), and toggle both sender bits together between zero and one. In original variables the sender fixes \(s_i=0\) and toggles \(a_i\). Then \(v=-u\) and \(|u|=\alpha\). Take \(a_j=+\), \(b_j=0\) and a pure superposition on \(s_j\) with probability \(t\) of one. The relative overlap after a common scalar is \(1-t+t\cos\alpha\). Choose \(t=1\) for \(\alpha\le\pi/2\) and \(t=1/(1-\cos\alpha)\) otherwise. The trace distance attains the bound with an input product even across the original qubits. This assumes the receiving block can implement the optimal binary measurement.

**Different access, different answer.** For all A inputs blank the q copy is frozen. The arc length is now at most \(\alpha\), attained by a balanced receiver source and a sender source toggle in the maximising context. The corresponding unrestricted block readout contrast is \(\sin(\alpha/2)\). If only A-diagonal readout is allowed the new cross-block signal of the copier is zero by telescoping, provided no external control wire sends the setting to the receiver. A setting that varies only \(s_i\) cannot exercise both copies in the full formula because \(q_i=a_i\) remains fixed. The three access regimes should not share one quoted influence value.

## Remaining adversarial checks

* A direct readout of either copy in its own block has perfect response to a change of its source bit for fixed blanks. Independent changes of other sources have no effect there. A policy that uses the result at i to choose the next source or gate at j adds a physical communication path. Compare with that wire disabled and hold every other policy fixed. Diagram paths are insufficient. Each \(V_d\) is an involution, so two uses without an intervention have zero end-to-end cross response, even when one use gives the maximum.
* Conditional data can fake an edge. With an independent fair bit \(Y\) at the receiver, retain only cases where \(Y\) equals a freely chosen sender bit \(x\). The retained contrast is one under the two choices while the receiver's unconditional marginal is unchanged. Acceptance rates can even be equal. Include failures, who compared the records, and where the selected output is available. Exact equality of the full law persists under conditioning on the same positive-probability event. Approximate equality can degrade by the inverse acceptance probability. Actual feedback must change something observable in the unconditional experiment, with a control disabling the feedback path.
* For a common one-use perturbation bounded by \(\epsilon\) in half-diamond distance, either optimal replacement contrast changes by at most \(2\epsilon\) by the triangle inequality and taking suprema. Unit versus zero edges remain separated by a half threshold for \(\epsilon<1/4\). Exact absence of weak spurious edges is not stable. For a fixed adaptive procedure with at most \(m\) uses, replacing each call within \(\epsilon\) changes the whole transcript law by at most \(m\epsilon\), by hybrid replacement and contractivity. A comparison of two perturbed ideal arms can lose twice that accuracy. No generic selection result follows from this special circuit.

The strongest surviving claim concerns distinct completed factor algebras with a fully priced, identical classical record interface, plus an exact classification of a different, anchored inverse problem. It supplies neither a geometry nor an emergent arrow and does not meet a unification bar. No external specialist has reviewed this note.
