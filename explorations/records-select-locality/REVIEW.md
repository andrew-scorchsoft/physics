# D211 · Independent algebraic check

OpenAI Codex, 29 December 2026. I checked the arguments in ECHO, RESET and the static construction in BLIND. I did no simulations and assessed neither priority nor experimental feasibility. This is an AI review. Its purpose is to tell an investigator which locality assumptions a reconstruction from records actually needs.

I tried four ways to falsify the result. Could an allowed process detect a gauge phase, could a correlated input exceed the strength formula, could adaptive timing beat the reset bound, or could a symmetry or resource mismatch remove the static counterexample? The three equalities survive with the scope below. The first attack succeeds if the initial-state condition is weakened.

## One necessary precision about the menu

Use a joint input of the form
$$
\sum_a |a\rangle\langle a|_A\otimes\sigma_a,
\qquad \sigma_a\ge0,\quad \sum_a {\rm Tr}\,\sigma_a=1,
$$
including every reference in the other factor. The phrase “classically correlated” is essential. Having a diagonal reduced state on A alone is insufficient. Take two addresses, $d=1$, $e(a)=(-1)^{a_1a_2}$ and the S,A,B state
$$
(|00,00,00\rangle+|11,11,00\rangle)/\sqrt2.
$$
The marginal on A is diagonal. One call takes A to 00 in both branches and gives opposite relative signs in the two devices. A joint S,B measurement distinguishes them perfectly without a reset. This input violates the joint condition.

Treat each invocation as an ordinary scheduled channel slot. Adaptive decisions use classical outcomes. A reset is the specified channel, with its discarded environment permanently inaccessible. In particular a swap with a clean auxiliary implements it only if the old bit leaves the accessible system. Independent access to a dilation or to coherent control over whether the reset happens would be an extra resource. All TV bounds concern unconditional transcripts, retaining failed attempts.

## Theorem 1 and the square convention

Every Kraus operator diagonal by A word commutes with the conjugating phase. A product across the reset bit and its spectators makes the reset covariant. Initial states and final effects are invariant under conjugation, so cancellation works separately for each recorded history. It also works for arbitrary repeated use and for coherent control by the word.

In a fixed spectator sector write $d_{uv}$ for bits $i=u,j=v$. For the two echo branches the phase at the end is proportional to $d_{10}/d_{00}$ and $d_{11}/d_{01}$ respectively. Thus, with $Y=-i|0\rangle\langle1|+i|1\rangle\langle0|$,
$$
\langle X\rangle+i\langle Y\rangle
= d_{11}d_{00}/(d_{10}d_{01}).
$$
Swapping reset and probe uses the opposite starting corner $y^{ij}$. Simply reversing the order of the prepared amplitudes would conjugate the answer. The discarded bit has the same value on both branches. Equality of squares for both devices leaves a constant relative derivative on each connected spectator cube, giving exactly (1).

With fixed S and B matrix units, only A-word phases remain in the commutant. This describes a restricted family. It does not classify all apparatuses compatible with a diary. The distinction between changing coordinates on one experiment and comparing two physical channels at fixed controls is indispensable.

## Theorem 2 and stability

Undo local XOR and use $p=a\oplus s$, $q=a$. Tracing the sender and spectators removes coherences between their distinct classical sectors. A spectator may still be entangled with the receiver. Its diagonal sectors induce a common ensemble of receiver states in both arms because the replaced sender is independent. Couple the two sender distributions and apply convexity to each common conditional state. The extra receiver B can only duplicate eigenvalues. The two relative angles give real representatives $0,u,v,u+v$ of width $|u|+|v|$. Below the threshold the shortest-distance argument therefore bounds the overlap below by $\cos\alpha$. With blanks the width is at most $\alpha$ on the occupied subspace.

Taking sender source zero, toggling sender A and using identical maximising spectator contexts in both layers makes $u=-v$ modulo $2\pi$. Receiver A in plus and receiver S with population $w$ on one give total weight $w$ equally split over the two opposite angles. The overlap is $1-w+w\cos\alpha$, including at $0,\pi/2,\pi$. For blank archives the one varying source and equal receiver superposition attain the single-layer bound. These tests use the full receiver algebra. The restricted echo need not realise the one-call replacement test itself.

The optimal equatorial binary measurement has TV gap $|c_d-c_e|/2$. Taking maxima preserves the error, and the clipped full-strength function has derivative of magnitude at most two. The uniform table bound follows by a two-word test with arbitrary spectators and a telescoping path through T. Here one needs the corresponding joint S preparation and readout. A uniform table error $\eta$ implies operator-norm change at most $2\eta$ per invocation after the gauge change. Adaptive hybrid replacement gives $2q\eta$ capped at one. Add experimental errors in half diamond norm for memoryless implementations or for conditional maps including retained memory. Single-call marginal tests on a device with unmodelled memory do not certify the hybrid premise.

One unresettable pair can hide an arbitrary pair term. With a known allowed edge set and freely variable pair terms only this is exactly the vertex-cover obstruction. The graph-sign row procedure uses one coherent probe and X read per other address. For $M$ contexts and two quadratures, the simultaneous failure bound is $4M\exp(-mt^2/2)$ for $m$ independent shots per quadrature. The stated error and shot constants follow. Gate counts for an unrestricted phase table can be exponential. No efficient general tomography claim follows.

## Theorem 3

Moving the conjugation through the process puts $\mathcal W_h^\dagger\mathcal R_i\mathcal W_h$ at the exceptional slot. In the 11 block its spectator phase is $h(1,r)/h(0,r)$, with this sign. The other diagonal block is unchanged and both maps erase the off-diagonal blocks. Hence the difference on any input and reference is the difference for $G$ versus identity applied to the positive 11 block, of trace at most one. The input with bit one attains the channel bound. Tracing that bit after any competing one-site channel leaves the rest unchanged, proving the minimisation over all one-site channels.

For each first-reset history the transformed pre-reset states agree. Its contribution is bounded by its weight times the same half diamond distance. The weights sum to at most one. One call alone gives identical diagonal A blocks for all tables, and a subsequent reset cannot turn off-diagonal blocks into diagonal ones. With two calls and bit i fixed to one the final S overlap is the convex average of $g$ up to a common scalar phase. A planar convex combination uses at most three contexts. The binary spectral projector of the state difference on S achieves the distance. The three-root example requires at least three spectator strings, so take $n\ge3$. It establishes a limitation of the two-word pure echo.

The label compression uses at most two independent binary difference vectors. When clearing the second vector one may use its pivot to clear its first coordinate without changing the first vector. A constant-size rotation on the compressed space and inverse compression suffice. The stated linear gate count assumes arbitrary pairs and supplied one- and two-qubit rotations. Quadratic sequential routing on a connected bounded-degree graph is an upper bound. Finding an optimal support and specifying precise rotations are separate costs.

## Static construction and calibration

BLIND maps the proposed chart to the laboratory by W, the reverse convention to ECHO. The CZ twist is self-adjoint. Its strength $c(i\to j)$ is a real normalised commutator, separate from the complex square and the replacement distance. Distinguish single-site pointer reads from parity comparisons on the common two-site edges.

For source zero, $(X+\sqrt3 Z)^2=4I$, giving $-I$ at the stated time. Source one gives $-iX$. Distinct target summands commute. Conjugating by the matching of CZ gates changes $X_t$ to $X_tZ_u$ while preserving the diagonal terms. Each matched pair contributes the nonzero two-site term $X_tZ_u+Z_tX_u$. The step requires two layers of $nr/2$ CZ gates and $r$ layers of $n$ controlled fan-out gates with source phases included. This checks the stated matched upper cost.

Pulling back $X_t$ through the full step cancels $Z_u$ and leaves the opposite source Z. Pulling back a source X gives its local phase rotation times the product of own target X and paired target Z. The Z generators fix the remaining edges. Thus the source degrees are $2r$ and target degrees two. Removing repeated target-mediated source adjacencies recovers G. The Hamiltonian support instead subdivides each edge twice. Both non-isomorphism tests survive arbitrary factor permutations.

For the cell perturbations, every output contraction in reference coordinates uses at most two cells. Its evolved norm change is bounded by twice the sum of their evolution errors. Taking a half commutator does not increase this estimate, irrespective of input support. Consequently $4\max_v\epsilon_v$ also bounds the change of every ordered strength, so a half threshold recovers the entire ideal graph for $\max_v\epsilon_v<1/8$. Exact absence for an incoming source outside those two cells follows from cell factorisation. The cell failure bound concerns the specified classical input word at the writing time, with ideal controls. A global perturbation of norm $\delta$ gives the stated $2\tau\delta$ strength bound and does not guarantee exact zeros.

Finally the phase-diameter argument bounds the distance of every unit contraction at site i to its constant-phase replacement by $d_i$. The commutator estimate uses the two endpoints separately. Integrating the uncalibrated bit first yields the stated product bound. Twisting only two targets at angles $\pi/2$ and $\pi$ keeps their Hamiltonian link present but changes the target-to-target influence from one to zero. The common links persist by the stated sector and reverse arguments. The many-target example accumulates a phase $\pi$ on the uncalibrated target although each individual calibrated phase error is at most $\pi/m$. It makes no fixed-degree claim.

The checked conclusions address identification given specified controls. They supply no preferred spatial geometry, arrow of time or unification result.
