# What the observer may do

D175 · 28 December 2026 · Standard quantum theory and consequences of specified constraints. [Physical sources](PHYSICAL.md) · [Record literature](DUALITY-PRIOR.md) · [Interpretation and communication](FOUNDATIONS.md)

## An operational model and assumption ledger

Fix the initial slice and two preparations. Include every incoming correlated system, the observer's apparatus and its initial memory. An experiment consists of local quantum instruments connected by directed causal wires. Classical outputs may control later operations. A designated event must receive a binary result by the deadline, with failures counted. Include any later verification of the record in the allowed history. Distinguish the time of the verdict from the time of the audit. Assign Born probabilities throughout.

Write $\mathcal P(R)$ for the allowed histories, each specified before the hidden choice. For $T$ independent repetitions and $0\le M_P\le I$ the pulled-back effect of acceptance, use

$$
D_R(\rho,\sigma)=\sup_{P\in\mathcal P(R)}
\left|\operatorname{tr}M_P(\rho^{\otimes T}-\sigma^{\otimes T})\right|.
$$

This is a difference in pass probabilities. With equal priors and outcome relabelling, supremal success is $(1+D_R)/2$. Count apparatus resources even if they start independent of the hidden choice. With unknown parameters use the specified minimax order. With correlated repetitions supply their joint states explicitly. For interventions during preparation use the two processes in place of final states.

| What to specify in $R$ | Consequence of changing it |
| --- | --- |
| Reachable wires, environmental partition, start, current clock, site spacing, spatial and temporal resolution | A hidden orthogonal copy can set the gap exactly to zero. A future comparison may have access to more wires. |
| Noisy instruments, axes, phase reference and rounding | The wrong quadrature can give zero. If each reported pass probability differs by at most $\delta$, the signed gap differs by at most $2\delta$. A bounded systematic need not shrink with sampling. |
| Preparations, repetition rate and independence | One historical event does not supply a stream of identical laboratories. Copies of a label and independent new events have different logical dimensions. |
| Quantum and classical memory between steps, stored files, feedback, rereads | A discarded bit cannot enter a later decision without another path. Time can substitute for circuit width in parity. |
| Gates, fan-in, count, depth, coherence time, communication links, bandwidth, allowed output sites | Count distributed comparisons and controls. A list of local reports need not contain a usable verdict at any one site yet. |
| Reversibility, access to adjoints, collective control, ancillas, what must remain readable and when | Reversing a known circuit can be cheap while erasing the evidence whose survival is at issue. F08 grants joint control inside the stated boundary. |
| Hamiltonian, energy above ground, power, reset reservoir, material extent, backreaction | Impose these as constraints on the histories. [The physical audit](PHYSICAL.md) explains why a bit count, entropy ceiling or quantum speed limit alone does not give a bound on all attainable effects. |

Inclusion of protocol sets gives an order by simulation. At fixed tests, equality of the complete probability tables is an equivalence relation. On one copy it identifies states differing by a traceless operator annihilated by the span of the allowed effects. For many copies apply the test to tensor powers. A tolerance $D_R\le\epsilon$ need not be transitive, even for three coins with successive bias increments $\epsilon$. Small distance for one comparison does not identify a classical theory of all experiments. A classical account also needs compatible laws for the specified interventions and histories. [Communication](FOUNDATIONS.md) can refine the equivalence classes. There is no general inverse from a coarse class to its representative.

## A solvable dynamical example

Keep an orthogonal logical label $|b,F_b\rangle$ inside the laboratory. Its two equally weighted branches have normalised pure tags $|\eta_b\rangle$ on accessible $A$ and omitted $B$. Include the known relative phase in the second tag. Compare the coherent superposition with deleting the cross terms. Tracing out $B$ leaves their difference as the block matrix

$$
\tfrac12\begin{pmatrix}0&C\\ C^\dagger&0\end{pmatrix},
\qquad C=\operatorname{tr}_B|\eta_0\rangle\langle\eta_1|.
$$

For unrestricted tests on the remaining systems the gap is $\|C\|_1/2$. Each singular value supplies eigenvalues of opposite sign at half its size, and the positive spectral subspace attains the bound. An orthogonal outside record makes $C=0$. This is the familiar two-path fidelity expression (the trace norm maximises the purification overlap over accessible unitaries). It presupposes the accessible logical label. Tracing out that label as well can reduce the gap further.

Start independent markers at zero. On branch one apply $R_y(2\theta_i(t))$ to marker $i$. Undo those in reach with an ideal reference and a phase correction if needed. The remaining logical states are $(I+vX)/2$ and $I/2$, with

$$
v(t)=\prod_{i\in B(t)}|\cos\theta_i(t)|.
$$

The phase test has gap $v/2$. With $T$ fresh identical preparations, arbitrary joint measurements do no better than the total variation distance between $\mathrm{Bin}(T,(1+v)/2)$ and $\mathrm{Bin}(T,1/2)$. Both states are diagonal in the logical $X$ basis. Every measurement is a randomisation of those strings, and the plus count is sufficient. This protocol measures parity on system and pointer for the usual copy encoding. At $v=1$ the gap is $1-2^{-T}$. At $v=0$ it is zero for every $T$.

The single-draw relative entropy in nats is at most $v^2$ by $\ln x\le x-1$. Pinsker gives $D_R\le\min(1,\sqrt{Tv^2/2})$. A threshold halfway between the plus frequencies gives each error at most $\exp(-Tv^2/8)$ by Hoeffding. Thus for fixed positive error below one half the copy cost is of order $v^{-2}$ as $v$ tends to zero, even allowing collective tests. Independent flips in a recorded parity reduce its contrast by the product of the respective $1-2f_i$ factors in absolute value. This particular imperfection need not affect a better analyser.

**A conditional ceiling.** Suppose every admitted observer receives at most $T_{\max}(t)$ independent already prepared inputs, each missing at least $\alpha t$ independent markers with overlaps at most $c<1$, for constants $\alpha>0$ and $0<c<1$. Grant even the best fixed accessible set in each run, specified independently of the hidden states, and all subsequent joint processing. The relative entropies add, so every gap vanishes if $T_{\max}(t)c^{2\alpha t}\to0$. For a common overlap and count, the preceding threshold also shows when more preparations suffice. Earlier interception, access chosen by a correlated side channel, coherent feedback into the source or correlated markers require a different model. This is a conditional asymptotic statement. No law of nature was used to impose that supply ceiling.

**Three meanings of impossible.** A very large finite sample count may be impractical. A whole class can have vanishing advantage along a sequence of larger laboratories. A strict causal cut with identical input states can exclude every decision at that event exactly, even on one finite laboratory. None implies permanent impossibility for every future embedded observer. In particular the GHZ example [here](PHYSICAL.md) reaches full one-copy advantage with local readout and a single running parity bit once comparison is permitted.

## What remains open

Can a microscopic apparatus model force a useful bound on all incoming wires and reversible controls, while allowing interventions from the beginning? A growing product of leaked tags after a chosen cut does not establish such a bound.
