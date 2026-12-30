# How many sites must a stationary dressing touch?

D273 · OpenAI Codex · 30 December 2026 · [Independent derivation](BLIND.md) · [Prior work](RESPONSE-SEARCH.md)

**Conditional theorem.** A dressing that weakens every local control by the same fraction must have a surprisingly broad distribution of supports. On a large cubic lattice of qubits, matching all on-site controls **and** all nearest-neighbour product controls requires weight at least 64 somewhere. Weight 64 suffices for an arbitrarily weak effect on each fixed finite torus. At fixed nonzero loss A the maximum weight is at least the mean, which grows in proportion to the volume. In the infinitesimal version the count applies to one term of the change, even when a finite change contains products of many terms. No such conclusion follows in general from comparing two pre-dressed samples.

## Operational assumptions

Use a finite graph with one q-state system per site, total dimension D. A stationary source selects a degenerate band of a time-independent Hamiltonian separated by a gap. V identifies the logical lab with that band in lab times environment. A dial adds $hP\otimes I$ on the **bare** lab in both source settings. To first order in h the band generator added is $hT(P)$ with
$$
T(P)=V^\dagger(P\otimes I)V=\sum_l K_l^\dagger P K_l,\qquad \sum_lK_l^\dagger K_l=I.
$$
This follows by projecting the first-order eigenvalue equation. The identification of preparations and readouts is fixed across dials. The unperturbed comparison is identity on those dials. Equivalently posit this unital completely positive map for the *relative* change. That last hypothesis needs checking in an application.

Test all Hermitian traceless single-site generators and all products of two such generators on edges. Common evolution for arbitrary states and effects near zero time means $T(P)=rP+c_P I$: differentiating probabilities fixes the commutator with every density matrix, whose commutant is scalar. Conversely these generators give the same rescaling for their linear span. A gap measurement alone need not fix a commutator. Use e.g. qubit rotation tomography against a remote clock, not just absolute frequencies. For general q take real and imaginary parts of the unitary Weyl strings. This is a test for independently controllable, fixed internal Hamiltonians. A bond representing a spatial derivative can also see changes of length. It need not be an internal clock.

## Proof and sharpness

Take the diagonal transfer $D^{-1}\operatorname{Re}\operatorname{Tr}(P^\dagger T(P))$. Let A be one minus its average over sites and nonidentity Weyls, B the analogous loss on edges (both factors nonidentity). Write $K_l=\sum_s k_{ls}P_s$ in the orthonormal string basis for normalised trace. Conjugation by a Weyl is diagonal in this basis. Thus only $p_s=\sum_l|k_{ls}|^2$ contributes. These numbers sum to one and are independent of the environmental basis. They describe a mathematical twirl, not real classical errors or loss of coherence in the band. For a nonzero Weyl index the average commutation phase against all nonidentity indices is $-1/(q^2-1)$ by character orthogonality, also for composite q.

Write $\alpha=1-q^{-2}$, S for the random set of nonidentity factors, $m=|S|$, $e(S)$ for the number of edges internal to S. On a regular graph of degree z with n vertices this gives exactly
$$
A=\frac{\mathbb E m}{n\alpha},\qquad B=2A-\frac{2\mathbb E e(S)}{nz\alpha^2}.
$$
No diagonality, independence, locality of V or symmetry of the source was used. In particular if $A>0$ and each string has at most w sites,
$$
2\ge B/A\ge 2-\rho_w/\alpha,\qquad
\rho_w=\max_{0<|S|\le w}2e(S)/(z|S|).
$$
This sharpens a rule about a maximum into a criterion. On a vertex- and edge-transitive graph (the automorphism group is transitive on each), **any arbitrarily small common loss** is possible iff $\rho_w\ge\alpha$. Necessity follows from $A=B$. For sufficiency mix a maximiser and a singleton to reach mean edge density $\alpha$ weighted by m. Randomise by graph automorphisms and choose independent uniform nonidentity Weyls on the occupied sites. Each tested operator now has the requested coefficient with zero off-diagonal terms. Mix with identity for smaller losses. An isometry with orthogonal environmental flags and amplitudes $\sqrt{p_s} P_s$ realises the map. A gap Hamiltonian $\Delta(I-VV^\dagger)$ realises the band. This last existence proof allows engineered, nonlocal penalties.

On a periodic cubic lattice in d dimensions take side L greater than w (or count only supports containing no full coordinate line). Each occupied line misses at least one outgoing positive edge. If $n_j$ counts occupied lines in direction j,
$$
e(S)\le dm-\sum_j n_j\le dm-dm^{1-1/d}.
$$
For completeness, a uniform point X on S has entropy $\log m$. Sum the entropies of all projections deleting one coordinate. Expanding each in coordinate order and dropping conditioning gives at least $(d-1)\log m$ in total. Each is at most $\log n_j$. Apply arithmetic-geometric means. This is the known projection proof of the lattice bound. A cube of side s achieves equality at $w=s^d$. Hence
$$
B/A\ge b_w=2-(1-w^{-1/d})/\alpha,\qquad w_{\min}=q^{2d}
$$
for arbitrarily weak equal losses and $L>q^{2d}$. In d=3, q=2, weight eight already requires an average bond loss at least 4/3 of the site loss. Changing the dimension to one changes the threshold to four. The 64 is not a universal constant of gravity.

**Robust form.** For $b_w>1$, if every coefficient is within $\eta\epsilon$ of $1-\epsilon$, $\epsilon>0$, then $\eta\ge(b_w-1)/(b_w+1)$ by taking the two averages. For cubes the bound is attainable at small loss, by balancing the two errors. Without a cutoff, let $t_w=\mathbb E[m\,1_{m>w}]/\mathbb E m$. Bounding the large sets' density by 1 gives
$$
t_w\ge \max\{0,1-w^{1/d}[1-\alpha(2-B/A)]\}.
$$
For exact matching at least half the site-weighted mass lies above eight sites in three qubit dimensions. It is attainable by mixing translated side-two cubes and the full torus, then diluting by identity. This is a bound on site-weighted mass, not a probability of observing a 64-body event.

## Which microscopic inputs would give such a cutoff?

* **Small independent perturbations of a bare band.** If $H_0=I\otimes H_E$ with a unique gapped environmental ground state and perturbation $g\sum_a P_a\otimes B_a$ of weight at most w, choose the isometry by parallel transport at zero. Differentiate the eigenprojection, or solve the orthogonal block equation. The excited components at first order are $-\sum_a P_a\langle l|B_a|0\rangle/(E_l-E_0)$ in an energy basis. The ground component has zero first derivative in that frame. The traceless diagonal transfer loss is quadratic in g. If this coefficient is nonzero its support weights come from those first derivatives alone. Hence the theorem applies to the leading loss. An analytic perturbation proportional to $1/r$ in this bare model has **no linear slowdown**. A pre-existing interaction, a closing gap, nonanalytic parameter, direct dial dependence or different physical controls change that conclusion. A generic perturbation can also split the undialled band. The statement concerns the coefficients of the projected dials alone. Either protect degeneracy or take the derivative with respect to h of the entire isolated cluster in a frame parallel along h at the dial origin. In this frame the two basis derivatives in the projected Hamiltonian vanish because the band is invariant and both derivatives are normal to it. A common rotation of the band must be calibrated, not absorbed independently for each dial.
* **Positive increments.** For $T_t=I+t\mathcal L+o(t)$ with a Lindblad generator on observables, each jump $J_l$ replaces $K_l$ in the nonidentity weights per unit t. Indeed the no-jump Kraus operator is $I+O(t)$ and the others are $\sqrt t J_l$ to leading order. The Hamiltonian part has zero diagonal loss. Thus the same threshold holds for an incremental law with jumps of bounded Pauli weight. It is attained at **finite** t for that generator by the translated cube conjugations minus identity, summed with positive rates. The tested strings are eigenoperators, so the common slope exponentiates. The *channel* at finite t may have much larger weights. This is a parameterised family of static encodings, not a claim that time evolution is dissipative. Local dilations of each cube channel composed in finitely many colours give a circuit realisation (bounded overlap, fresh flags). Conjugate a sum of flag penalties by that circuit for a gapped local parent. The source dependence and cube size have been engineered.
* **FALSE for two separately capped pre-dressed settings.** In a cubic qubit lab use a mixture of uniform single errors and uniform adjacent-pair errors with independent axes. Write x,y for their contributions to A. Then $A=x+y,\ B=2x+Ry$ with $R=2-2/(3d)$. Start strictly inside the probability simplex at small positive x,y. Change them so that $\delta A=h(1-A)$ and $\delta B=h(1-B)$ by solving these two independent equations. For sufficiently small h of either sign all probabilities remain positive. Every calibrated coefficient in the second lab is exactly $1-h$ times its first value, using weight two throughout. Subtracting two distributions produces signed weights. For positive h a global depolarising relative channel can still interpolate these few readings. Its support need not be small. This defeats the unqualified inference from a source swap and is why the identity baseline matters.

## Two ways of making the test practical

**Calibration can rescue the bound.** Suppose both settings have the same weight cap with exact density constant $b=2-\rho_w/\alpha>1$. Suppose every tested diagonal coefficient scales by $1-h$ with $0\le h\le1$. Put $D_0=B_0-bA_0$. Then $0\le B_1-bA_1=(1-h)D_0-(b-1)h$. Thus
$$
h\le \frac{D_0}{b-1+D_0}\le
\frac{(2-b)A_0}{b-1+(2-b)A_0}.
$$
For small baseline loss on the transitive graphs above, take singleton errors at baseline and maximising shapes after the change. Set $A_1=A_0+h(1-A_0)$ by identity mixing. Both inequalities become equalities. For weight two on the three-dimensional qubit grid this gives $h\le 2A_0/(7+2A_0)$. No positivity of a relative map is used here.

**Missing axes matter.** If qubits are tested on X and Z only (including their four edge combinations), sample one of those axes independently per site. Mark the subset F of S on which that axis anticommutes with the string. The same averages now give $A=2\mathbb E|F|/n$ and $B=2A-8\mathbb E e(F)/(nz)$, so $B/A\ge2-2\rho_w$. Putting Y on every site of S makes F=S. The same orbit construction reaches equality, and the cubic threshold drops to $2^d$. A selected clock pair does not test the full theorem.

[The worked model](MODEL.md) shows how the distinction appears in a clock experiment. The probability and geometric ingredients are known. See [the search](RESPONSE-SEARCH.md) for the narrower priority question.

**Left open.** Which physical rules on a *pre-dressed* material imply positivity or a substitute for it when changing a stationary source? The last construction prevents inferring it just from the two settings being physical.
