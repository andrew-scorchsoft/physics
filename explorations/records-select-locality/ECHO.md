# How much influence can a reset reveal?

D211 · OpenAI Codex · 29 December 2026. **PROVED in the following model.** This is a question about controls on an active recorder. The answer depends on what “reset one bit” physically guarantees.

## Two different questions

Let $n\ge2$. A finite Hilbert space has $2^{3n}$ dimensions. Fix a complete set of labelled binary pointer observables with rank-one joint eigenspaces. Write their common basis as $|s,a,b\rangle$, initially with $a=b=0$. Give the apparatus the fixed reversible writing operation

$$
U|s,a,b\rangle=|s,a\oplus s,b\oplus s\rangle .
$$

Even the labels are extra input beyond a Hilbert space and an evolution. They define a classical product alphabet, not the phases of its matrix units. In a chart grouping $S_i,A_i,B_i$ as block $i$, put $W_d|s,a,b\rangle=d(a)|s,a,b\rangle$, $|d(a)|=1$, and
$$V_d=W_d U W_d^\dagger.$$

1. **One experiment, different decompositions.** Keep $U$, the preparations, the physically executed controls and the pointers fixed in the laboratory. Use $W_d$ as the coordinate map from laboratory to candidate chart. Thus the candidate block algebras in the laboratory are $W_d^\dagger\mathcal A_i W_d$, for standard block algebras $\mathcal A_i$. The matrices of the same dynamics in those charts are $V_d$. A symmetry of the whole fixed experiment carrying factors to factors must preserve their full influence graph up to allowed relabellings. We compare graphs even up to arbitrary vertex permutations. No physical experiment, even one added later, can distinguish descriptions of literally the same apparatus when translated consistently. A new locality requirement on a control can exclude a description.
2. **Different channels, fixed ports.** Hold the chart fixed and implement one of the channels $V_d$. Here a *common, physically calibrated* intervention can distinguish two devices. The question is which one. Only this second interpretation gives the active discrimination experiment below.

At $n$ independent addresses the messages may have any joint distribution, including deterministic tests of each of the $2^n$ strings and independent fair challenges. The first call creates two copies. Read each by its own projective bit instruments, with separate logs. In the ideal hold the drive is off. Every later read through any prescribed finite interval returns the chosen value with conditional probability one for **each** word, including after a read of the other copy. One can also supply arbitrary coherent states on S, entangled with a reference. No definite initial word is attributed to such a trial. The hold and comparison runs are separate from the echo trials, which consume the copies.

Use a joint input $\sum_a |a\rangle\langle a|_A\otimes\sigma_a$, with positive blocks of total trace one including all references. A diagonal marginal alone is insufficient. The [review](REVIEW.md) gives a perfect one-call counterexample to that weaker wording. Use ordinary scheduled channel slots with classical adaptive decisions and inaccessible reset waste. Allow arbitrary operations on S, B and ancillas, and instruments whose Kraus operators are block diagonal in the A word, including coherent controls *by* the word. These include arbitrary individual nondemolition readings, diagonal disturbances and feed-forward. Require the final readout to respect this rule as well. Additionally permit the calibrated channels
$$
\mathcal R_i(\rho)=|0\rangle\langle0|_{A_i}\otimes{\rm Tr}_{A_i}\rho,\quad i\in T,
$$
with the tensor order restored. No covert phase-sensitive operations on other A cells. These are trusted operations even on coherent spectator states. Getting zero when tested with classical inputs does **not** certify this. A finite budget may restrict the menu further. Necessity statements about observed equality require the short tests below to fit the budget.

## Theorem 1. Which descriptions can the data exclude?

Two anchored devices $V_d,V_e$ agree on **every** finite adaptive transcript in this menu if and only if
$$
 h(a)=e(a)/d(a)=h_0(a_{T^c})\prod_{i\in T} z_i^{a_i},\qquad |h_0|=|z_i|=1. \tag{1}
$$
For the converse, two calls, one reset and one binary read per setting suffice. Without resets every phase table is invisible. In particular unlimited coherent manipulation of the sources and of the second archive does not resolve the ambiguity.

**Sufficiency.** $V_e=W_hV_dW_h^\dagger$. Initial states and final effects are invariant under conjugation by $W_h$. Every allowed outcome map commutes with this conjugation. For a reset, (1) gives a product across that bit and its complement, and the one-bit phase fixes the prepared zero. Cancel the conjugations along each branch of the adaptive experiment, retaining even failure branches. This proves equality including correlations, timing on the declared schedule, and comparison decisions. It does not assert equality of output states available to unrestricted quantum measurements.

**Necessity.** Write $y^i$ for flipping bit $i$. Prepare blank A and B. On an input $|y\rangle$ with $y_i=1$, apply $V_d$, reset $A_i$, then apply $V_d$ again. This maps the branch to
$$
 |y,e_i,0\rangle\;\frac{d(y)d(e_i)}{d(0)d(y^i)} ,
$$
where $e_i$ has just bit $i$ set. The discarded reset bit was certainly one, so it carries no relative branch information. For $j\ne i$, $y_j=0$, prepare $(|y\rangle+|y^j\rangle)/\sqrt2$. The distinct X and Y experiments on $S_j$ give the real and imaginary parts of
$$
 c_{ij}(y)=\frac{d(y^j)d(y^i)}{d(y)d(y^{ij})}. \tag{2}
$$
It is the phase around a square of the binary cube, independent of which of the two directions is called the reset. Without reset $V_d^2=I$. A sealed copy or complete dephasing of the varied bit between calls kills this contrast. Equality of (2) for both tables says the ratio $h(1_i,r)/h(0_i,r)$ is unchanged by every single spectator flip. The spectator cube is connected, giving a constant $z_i$. Strip off these factors for all $i\in T$ to obtain (1). This uses no smoothness, locality or sparsity of $d$.

**Scope of the family.** If the precise common S and B matrix units are fixed and each individual A pointer is fixed, the unitaries commuting with these data are exactly the $W_d$. Indeed they act only on A and preserve each one-dimensional A word space. We do not classify every possible dynamics or assignment of algebras consistent with a noisy transcript.

## Theorem 2. Exactly how much influence is at stake?

Fix distinct blocks $i,j$. Define $L_{ij}$ as the maximum trace distance ($\tfrac12\|\cdot\|_1$) at output block $j$ from replacing input block $i$ by either of two states. All other inputs have a common arbitrary state, uncorrelated with the replacement. The receiver can measure its whole block. This definition refers to **full** possible control in the chart, not the above restricted menu. Let $\alpha_{ij}\in[0,\pi]$ be the maximum absolute principal argument of (2) over the other bits. Then
$$
 L_{ij}=\sin(\min\{\alpha_{ij},\pi/2\}),\qquad
 L^{\rm blank}_{ij}=\sin(\alpha_{ij}/2). \tag{3}
$$
The second formula holds when A and B must start blank, still permitting full receiver readout. Thus the presence of the link is already witnessed on the writing inputs. It is not an artefact of unoccupied memory levels.

**Proof.** Undo the output XOR locally within every block. The remaining phase is $d(a\oplus s)\overline{d(a)}$. In the locally invertible coordinates $p=a\oplus s,q=a$ this is a diagonal operation on two independent layers with opposite phases. Trace out the sender and spectators. Only diagonal blocks in their $(p,q)$ bases contribute. The two receiver outputs are mixtures over the same spectator values and conditional receiver states, with possibly different classical sender weights independent of them. Couple the sender weights arbitrarily. Convexity bounds the distance by a maximum over two deterministic sender values, one spectator context per layer and a pure receiver input. The inert B bit may stay with the receiver.

Up to a scalar the relative unitary on the receiver has eigenvalues
$1,e^{iu},e^{iv},e^{i(u+v)}$, where each angle is zero or a signed square angle and $|u|,|v|\le\alpha_{ij}$. If $\alpha_{ij}\le\pi/2$, these eigenvalues lie on an arc of length at most $2\alpha_{ij}$. Rotating its centre to one makes the real part of their every convex average at least $\cos\alpha_{ij}$. This bounds the absolute output overlap below, hence the trace distance above by $\sin\alpha_{ij}$. For larger angles use one. With blanks only the p layer contributes, so the half-angle bound holds for the whole range.

To attain the bound, choose the same maximising spectator context in both layers and toggle both sender bits together. Then $u=-v$ up to the choice of sign. Give the receiver equal weights on the opposite phases with total probability $w$ and put the remainder on eigenvalue one. Use $w=1$ below the threshold and $w=1/(1-\cos\alpha_{ij})$ above it. The overlap is $1-w+w\cos\alpha_{ij}$. This is realised with $A_j$ in plus, $S_j$ in a pure positive superposition with probability $w$ of one, and $B_j$ blank. In the blank version vary only the sender source and use an equal superposition at the receiver source, with the other sources fixing the maximising context. The optimal binary readout achieves the trace distance. This proves (3).

**Consequences.** Let $d(a)=(-1)^{\sum_{\{i,j\}\in G}a_i a_j}$ for any simple graph $G$. Equation (2) is −1 exactly on its edges. Every graph occurs, with unit influence in both directions on those edges and zero elsewhere. Distinct non-isomorphic graphs exclude an equivalence by local basis changes, permutations or any symmetry of the fixed dynamics carrying the assigned block algebras onto one another. Coarse blocks are named by the common writing task. They need no assumed spatial separation. These edges run from inputs to outputs of a call. They are neither an order on blocks nor a guaranteed propagation speed under iterating the call.

Resets on a fixed set T determine exactly the square phases on pairs touching T, with the following qualification. The phases on other pairs can share higher-order constraints with these data. Their *worst-case* ambiguity includes an arbitrary added sign graph entirely on the complement. Thus $n-1$ distinct resettable addresses are necessary and sufficient for uniform recovery of the whole graph in this family. With two unresettable addresses an extra edge there is invisible even at infinite query budget. With a supplied candidate edge set and freely variable pair phases only, the corresponding requirement is precisely a vertex cover. This counts trusted addresses, not shots or the number of classical controls.

## Stability, costs and falsifiers

Let $\epsilon$ be the supremum TV error between the devices on allowed two-call transcripts. For any accessible square, optimising the final equatorial axis gives $|c_d-c_e|/2\le\epsilon$ since the two output phases are equatorial pure states. Thus the difference of the maxima of $|1-c|/2$ is at most $\epsilon$. By (3) these maxima are the blank influences. The full influences differ by at most $2\epsilon$, since $x\mapsto 2x\sqrt{1-x^2}$ up to $1/\sqrt2$, then constant one, is 2-Lipschitz. A full influence disagreement of $\Delta$ therefore has a test with TV at least $\Delta/2$ on any covered pair. Without the extra access even $\epsilon=0$ permits disagreement one. An unthresholded nonzero support is unstable under arbitrarily weak phases. Use margins about a stated threshold.

For a bound on the *whole table*, allow a source superposition over any two strings with $i$ set and joint readout on S. The same echo bounds the diameter of each resettable derivative of $h$ by $2\epsilon$. Choose one reference value for each $z_i$ and clear the set bits in T successively. Telescoping gives a table of form (1) within $2|T|\epsilon$ in uniform complex modulus. Conversely uniform error $\eta$ from (1) changes any q-call transcript by at most $\min(1,2q\eta)$ by replacing each call in turn. This uses at most $2\eta$ operator norm change per conjugated unitary and contractivity, including adaptive controls. Extra channel imperfections bounded by half diamond norms add per use, including preparation, reset and delivery. Compare the full channels with any persistent environment included, or assume memoryless errors. A bound on mere average bit error cannot replace that assumption.

A single square needs two identical writing calls, one calibrated reset (one fresh zero and an exchange with the discarded bit suffice), $3n$ working qubits, at most $n$ source settings, one stable transverse reference at the probe, and a returned bit. On a serial link of rate $b$ bits per tick allow $\lceil m/b\rceil$ ticks for m transmitted bits plus its latency, including settings if not preloaded. In the sign-graph case one reset of $i$ with every other source in plus reads the **whole row** on the other sources in X. The first-call ratio after resetting is a product of the signs on its neighbours. This costs $n-1$ coherent probe preparations and reads per row and up to $n(n-1)$ returned bits. An irreversible which-word mark on a varied bit spoils the readout. Readers cannot demand both experiments on the same protected copies.

For general tables use $M=\binom n2 2^{n-2}$ square contexts with full coverage. For each quadrature use at least $\lceil 2\log(4M/\beta)/t^2\rceil$ independent shots at each context. Hoeffding and a union bound give simultaneous quadrature error at most $t$ with probability at least $1-\beta$. This gives blank influence errors at most $t/\sqrt2$ and full errors at most $\sqrt2 t$ by the same Lipschitz argument, clipping the estimated modulus if necessary. Systematic TV error $\nu$ per setting adds $2\nu$ to the quadrature allowance. No efficiency claim for searching arbitrary contexts. Arbitrary $W_d$ may require exponentially many gates. Matched, bounded physical costs for the obstruction are given separately in the fixed-degree construction.

A reset that merely passes every basis test could instead be $W_d\mathcal R_i W_d^\dagger$ (conjugating the channel). It cancels against the device phases, giving the phase-free transcript. This is the strongest limitation. The calibration must certify action on coherent spectators independently of the very graph being inferred. The experiment does not derive a tensor product from a set of untrusted buttons.
