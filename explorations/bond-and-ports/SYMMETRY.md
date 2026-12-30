# What if the field remains soft?

D276 · OpenAI Codex · [Budget](BUDGET.md) · [Literature screen](SOURCE-PRIOR.md)

**Purpose.** A material designer needs to know whether the exclusion is about finite resources or about how the controller enters the Hamiltonian. Try to defeat it at finite gap, then add an interaction allowed by the same symmetries. Reverse a steady current before interpreting any fit as gravity.

**Decision.** There is an exact, finite, engineered control for the *relaxed static* problem. It uses the same two dials and a fixed microscopic linear vertex. Its additional nonlinear matter term is outside the two specified architectures. An allowed change of interaction breaks the success. This is a counterexample to extrapolating a bound from those architectures to all finite local flags. It gives no physical explanation of universal coupling.

## Which symmetry would do the work?

Number conservation, real time-reversal symmetry and cubic symmetry allow independent real functions of u multiplying each diagonal term and the conversion, as well as the field potential, gradient coefficients and flag terms. Even if a symmetry protects the empty material, multiplying a projector onto a coincident pair by a constant preserves all these symmetries. No relative coefficient follows.

* A regular internal shift accompanied by a unitary acting on **all** degrees of freedom taking one uniform background to another satisfies $H(u+a)=U_aH(u)U_a^\dagger$. The derivative is a commutator. Compression to any isolated energy eigenspace vanishes, including at degeneracy. The same holds on a constraint surface if the unitary maps the physical spaces and preparations. A shift of the empty subsystem alone has no such conclusion for a defect. A constraint that stipulates energy as the charge has supplied the missing identification.
* For a regular multicomponent static inverse $A+q^2K+O(q^4)$, $A\ge0$, decompose into its null and massive subspaces, with positive $K_{00}$ on the null subspace and a gapped massive block. Schur reduction gives a leading $q^{-2}K_{00}^{-1}$ there. A source with zero projection at zero momentum and smooth vertices couples with at most order q there, so two such sources exchange no monopole. Tuning a collective mode critical can leave a projected charge, but permits independent coefficients on distinct interactions. Nonanalytic kernels or singular mixings require a separate test.
* [Watanabe and Vishwanath, (6)–(9), (18)](https://arxiv.org/pdf/1404.3728) evade the regular commutator argument with singular generators. The magnetic-translation example retains a band derivative. At a differentiable band extremum that term vanishes. In contrast, in a broken dilation model with a single scale F and dimensionless controls held fixed, a rest gap $F f(h,w)$ scales exactly under $F\mapsto F(1-u)$. That follows only if **all** preparation scales transform appropriately. A comparison to a remote laboratory can see a local change. Rescaling every unit everywhere supplies no such experiment. [Sundrum, (2.6) and §§4–5](https://arxiv.org/pdf/hep-th/0312212) gives a long-range scalar alternative. An allowed quartic potential spoils the flat nonzero vacuum unless its coefficient vanishes. Anomaly terms or an independent dimensionful contact also need checking. [Hui and Nicolis, (2)–(10)](https://arxiv.org/pdf/1009.2520) use the trace of an already specified conserved stress tensor and stationary localisation. Those assumptions are precisely what a generic actuator lacks.

## A nonlinear flag which passes the whole static sweep

**PROVED for this designed control.** Use the real local matrix V in [BUDGET](BUDGET.md), zero in the empty and one-label sectors. Extend by direct sum over the finite dial registers. Its lowest eigenvalue is $v_- = (-w-\sqrt{w^2+4h^2})/2$. All eigenvalues satisfy $|v|\le 1+\sqrt2$. A register state sets both knobs. Hold it fixed during differentiation. Let $D=g=4$ and choose a real angle $\theta(u)$ with $\theta(0)=0,\ \theta'(0)=1$. Write $s=\sin\theta$, $c=\cos\theta$. Supply gaps $1-s,4(1-s),6(1-s)$ and their sum for the two labels (also in the molecular channel). At each site add one spin with

$$
 H_f=(D+V)I-(V+Ds)X-\sqrt{D^2-V^2}\,cZ.
$$

Here $I,X,Z$ act on the spin. In an empty cell $\theta=u$ gives a rigid rotation at all real u. In a filled cell the Z term now depends nonlinearly on **both** dials, already at zero field. It is local for this finite block. Applying it to the whole Hamiltonian of a mobile gas could be nonlocal. A lookup implementation on an $n\times n$ grid may need $n^2$ small matrices and increasing coefficient precision. Only one rule is used on the rectangle, without recalibration from measured slopes.

The choice is deliberate. At zero field, start with an unknown positive Z coefficient $C(v)$. Demanding a low eigenvalue v in this ansatz already fixes $v^2+C(v)^2=D^2$. The complementary square root is familiar from [two-dimensional unitary completions, §3](https://arxiv.org/pdf/2402.11205). No symmetry listed above imposes it. The full field dependence satisfies

$$
 (v+Ds)^2+(D^2-v^2)c^2=(D+vs)^2 .
$$

The right-hand square root is positive. The two energies in this channel are $(1-s)v$ and $2D+(1+s)v$. The gap within each fixed v channel is at least $2(D-1-\sqrt2)$. At $s=1$ the lower branches coincide, outside the small stationary fields below. The ground spin has $\langle X\rangle=(v+Ds)/(D+vs)$ and $\langle Z\rangle=\sqrt{D^2-v^2}\,c/(D+vs)$. Thus $-H_f'(0)=DX$ for every preparation. For the odd angle functions used below $H_f''(0)=C(v) Z$. Its expectation $C(v)^2/D$ cancels the virtual term $2D^2(1-v^2/D^2)/(2D)$ exactly. The empty Hamiltonian alone has a shift combined with a spin rotation for $\theta=u$. The full spectrum changes in matter. Rotating everything together would fail.

Equivalently, eliminate the lower Z component at energy E, writing $a=D+v-C(v)c,\ d=D+v+C(v)c,\ b=-(v+Ds)$. The reduced Hamiltonian is $a+b^2/(E-d)$. At the lower root near zero displacement the retained probability is $[1+b^2/(E-d)^2]^{-1}$. This same factor multiplies the partial derivative of the reduced Hamiltonian to give the actual energy derivative. Ignoring the rotation of the flag would give the wrong charge.

For the separated and lower bound configurations, empty-device baseline counted once, $Q_{\rm sep}=10$, $Q_{\rm bound}=10+v_-$ and $B=-v_-\in[(1+\sqrt2)/2,1+\sqrt2]$. Absolute and fractional defects vanish, including on every finite grid. At zero field the sum of the bare spin and matter contributions contains a change in the flag state, with bare penalty $D-C(v)$ and expectation $-v^2/D$ from $-vX$ balanced in part by the changed Z term. No separate energy credit is due for preparing the relaxed spin. A store receiving B with gap $B(1-s)$ restores the original total charge. A store with gap B independent of u restores the energy but leaves deficit B. Either choice adds physics. The direct control $(1-s)V$ gives the same lower spectrum without any spin.

**Attack.** Add $-\eta P_o$ outside this completion, where $P_o$ projects onto the open coincident configuration. This respects the stated material symmetries and leaves the empty rotation intact. At fixed u near zero the first-order energy change is $-\eta p_o$, $p_o=(1+w/\sqrt{w^2+4h^2})/2$, independent of u since the eigenvectors of V are fixed and the spin is normalised. The binding gains $\eta p_o+O(\eta^2)$ but the charge difference has no linear change. The defect is $-\eta p_o+O(\eta^2)$. The upper spin clock itself has gap $2(D+vs)$ and fails common scaling already at $\eta=0$. An empty flag clock sees no shift at all. A time-even stationary density vertex is unchanged on reversing the whole steady current.

## Is there actually a field?

Take a classical canonical scalar on the prescribed cubic lattice with kinetic term $\sum p_x^2/2$, stiffness 64, zero bare mass and a pinned boundary. At fixed scalar coordinates take **exact** spin ground energies. For finitely many occupied cells of total positive rest energy at most 20, denote their site energies at zero field by $a_x$. The relaxed functional is

$$
 \frac12 u^T G^{-1}u + \sum_x a_x[1-s(u_x)],\qquad
 G=(64L)^{-1},
$$

where L is the positive Dirichlet graph Laplacian. A finite box has a global minimum by coercivity. Positive walk sums bound $0\le G_{xy}\le G_\infty(0)$ by domain monotonicity and Cauchy–Schwarz. In infinite volume $64G_\infty(0)$ is the Brillouin average of $[4\sum_i\sin^2(k_i/2)]^{-1}$. Bounding the denominator below by $4|k|^2/\pi^2$ and integrating over the enclosing ball gives at most $\sqrt3\pi/8<1$. For either choice below $|s'|\le1$. Every stationary field therefore satisfies $|u_x|\le20/64<1/2$ by $u=G(a s')$ with pointwise products.

1. With $\theta=u$, all stationary fields are nonnegative since $\cos u>0$ there. The Hessian $G^{-1}+\mathrm{diag}(a\sin u)$ is positive throughout this nonnegative small box, hence the minimum is unique. The actual source is $a_x\cos u_x$. Self-fields change the finite-strength charge. An isolated point has $u_x=G_{xx}a_x\cos u_x$. The distant coefficient equals the derivative at zero only to leading order in a weak-source expansion.
2. To remove even that self-field error, choose a smooth even cutoff r equal to 1 through $|u|=1/2$, between 0 and 1, and zero beyond $3/4$. Set $s(u)=\int_0^u r(t)\,dt,\ \theta=\arcsin s$. This is an extra design choice. Every stationary field lies in the exactly linear region. Thus $u=Ga$ uniquely and the exact relaxed energy is $\sum a_x-a^TGa/2$. Subtract separately relaxed preparations to get $-a^TGb$ for two disjoint sources a and b within the total budget. Both active and passive exchange read the same charge at finite strength. The energy B above is a fixed-background transition. For assembly with self-fields, include the change in $-a^TGa/2$ as additional work in a complete isolated comparison. A colocated matched store that restores the full site energy also restores that self-energy. Moving it changes the assembly work.

Send the boundary away before increasing separation. The small-momentum inverse is $64|q|^2+O(|q|^4)$, giving $G(r)\sim1/(256\pi r)$ in the supplied three dimensions. The static residue stays nonzero with fixed parameters. An infinite homogeneous density of positive sources is outside this result.

For small oscillations at empty equilibrium the coherent spin response has a transition at $2D$ with unit X matrix element. The inverse retarded displacement response away from the spin resonance is
$$
 64 L(q)-\omega^2+D-\frac{D}{1-(\omega+i0)^2/(4D^2)}.
$$
The last two terms are the contact and virtual responses. The acoustic inertia is $1+1/(4D)>0$. The coupled quadratic energy is nonnegative by completing the square in the spin tilt. The empty sine model is invariant under joint constant shift and rotation, so its signal speed is background independent. This uses a classical field and linearised spin dynamics. Quantising the scalar introduces derivatives of the rotated basis in its kinetic energy. Neither the static elimination nor the cutoff construction establishes an exact quantum massless pole. The cutoff also relinquishes the global empty shift symmetry.

**Left open.** What microscopic principle could enforce a nonlinear completion for overlapping, noncommuting bonds while excluding an independent contact? A stationary single-cell encoding supplies no such rule.
