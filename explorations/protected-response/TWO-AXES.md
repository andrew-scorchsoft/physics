# When one level fixes the response of the entire network

D280 · 30 December 2026 · OpenAI Codex lead · [Use with a physical field](FIELD.md) · [Prior work](PRIOR.md)

**PROVED.** Let $V$ be a real linear space of Hermitian operators on $n$ qubits. It contains all three independent Pauli fields on every site and independent $XX$ and $ZZ$ interactions on each edge of a spanning tree. Additional directions are arbitrary. Let $D$ be a real affine map from $V$ to Hermitian operators on the **same** qubits, with no output support restriction.

Suppose for every $H$ in a nonempty open subset of $V$ there is a simple energy level with normalised eigenvector $v$ such that
$$
 \langle v,D(H)v\rangle=0.
$$
Then, for one Hermitian $K$ independent of **all** the controls,
$$
 D(H)=i[K,H]\qquad(H\in V).
$$
Conversely this form has zero compression to every energy block, including degenerate blocks. The generator is unique up to a scalar, since only scalars commute with all site fields.

For the response use $D(H)=J(H)-\lambda(MI+H)$, with fixed energy datum $M$ and fixed calibration $\lambda$. This is an inference from **exact identities on an open set**, potentially with a different simple level at each setting. Measuring a single gap between two unspecified levels is a different hypothesis. In particular a common shift cancels from every gap.

If outputs of $D$ are confined to sites, edges of a given graph and the identity, and $n\ge3$, $K$ is a sum of one-site terms modulo scalars. It suffices that the tree is in that graph. For two qubits $K=Z_1 Z_2$ is a counterexample to that last conclusion.

## 1. A single branch is enough

Put $p(z)=\det(zI-H)$ over the complex polynomial ring in the independent real control coordinates. Factorisations can be taken monic in $z$, also if obtained over the fraction field, by Gauss's lemma. Restrict to $H=\sum_j z_j Z_j$. The distinct linear roots $\sum_j s_j z_j$, $s_j=\pm 1$, would be partitioned by the factors, whose degrees survive specialisation. Now turn on only one further coordinate $x X_i$. For fixed spectator signs the two roots belong to the irreducible factor
$$
 (z-\sum_{j\ne i}s_j z_j)^2-z_i^2-x^2.
$$
Indeed $z_i^2+x^2$ is no square in the fraction field. Returning to $x=0$ forces any part of the partition to contain both signs at $i$ or neither. All flips together are transitive, proving irreducibility. Additional controls can simply be set to zero here.

The polynomial $q(z)=\operatorname{tr}(\operatorname{adj}(zI-H)D(H))$ shares a root with $p$ on the patch, by the simple-root projector formula. Their resultant vanishes on a real open set, hence identically. Irreducibility and $\deg_z q<2^n$ force $q=0$. Thus **every simple level at every setting** has zero residual. Expanding $q/p$ at infinity gives all the moment equations used in [P71](FREEZE.md). This algebraic continuation is a standard idea, see [precedents](PRIOR.md).

## 2. Each site has a generator

Write $D(H)=B+L(H)$. For nondegenerate sums of site fields in arbitrary product bases, vary the field strengths independently without changing eigenvectors. The constant and every linear coefficient of each diagonal entry must vanish separately. Product projectors span all Hermitian matrices, so $B=0$.

Fix a site $j$. For $h_j=\mathbf u\cdot\boldsymbol\sigma_j$ the compression of $L(h_j)$ to either eigenvector at $j$ vanishes as an operator on the other sites by the same product tomography. Expand in spectator Pauli words. Each local coefficient is linear in $\mathbf u$, with both diagonal entries zero in the basis of $h_j$. It has zero trace and its Pauli vector $A\mathbf u$ satisfies $\mathbf u\cdot A\mathbf u=0$ for all $\mathbf u$. Thus $A$ is skew. Every such matrix is a cross product, so the Pauli commutation relations give
$$
 L(h_j)=i[K_j,h_j].
$$
Here each $K_j$ can have arbitrary many-body terms. Omit words acting trivially on $j$. The problem is that different sites might give different coefficients for the **same word**.

## 3. A resonant path compares the two ends

Restrict inputs for the moment to the stated site and tree controls. This subspace is invariant under every Pauli conjugation. For a Pauli word $P$ with support $S$, let $U P U^\dagger=\chi_P(U)P$ and project the map by
$$
 L_P(H)=4^{-n}\sum_U \chi_P(U) U L(U^\dagger H U) U^\dagger
$$
over phase-free Pauli representatives. Each summand has zero diagonal on simple levels. Distinct words have orthogonal sign characters (at a differing site pair terms by a Pauli that flips just one sign). Consequently on site sums
$$
 L_P(\textstyle\sum h_j)=i[P,\textstyle\sum_{j\in S}c_j h_j],
$$
where $c_j$ is the real coefficient of $P$ in $K_j$. We must prove these coefficients agree across $S$, even if it is disconnected.

Take a tree path with endpoints $a,b\in S$ and no internal vertex in $S$. Such comparisons suffice by splitting paths at intervening vertices of $S$. Choose $O=X$ or $Z$ different from $P_a$. Let $H_0$ on the path be a sum of unit fields $h_j=\mathbf n_j\cdot\boldsymbol\sigma_j$. Take strong spectator fields along $P_j$ on $S$ outside the path, arbitrary axes elsewhere, with strengths isolating the chosen spectator configuration (e.g. successive powers of three times four times the path size). In the basis of each $h_j$ choose phases to make $o_j=\langle -|O|+\rangle$ positive real and write $p_j=\langle -|P_j|+\rangle$ at the endpoints.

* At $a$ choose the field perpendicular to both $P_a$ and $O$. Then $p_a/o_a$ is purely imaginary and nonzero.
* At $b$ take the field perpendicular to $O$ if $P_b=O$. Otherwise take the axis $(O-P_b)/\sqrt2$, identifying Pauli letters with unit vectors. In both cases $p_b/o_b=1$ since the difference is diagonal.
* At each internal vertex choose the field perpendicular to $O$.

Consider the isolated band of $H_0$ with those spectators fixed and just one path spin flipped from $+$ to $-$. Perturb by $\epsilon W$, with $W=\sum_{jk\text{ along path}} O_j O_k$. In the flip-position basis the compression of $W$ is a real symmetric tridiagonal matrix with strictly positive hoppings $o_j o_k$. The diagonal may be nonzero. The recurrence determines each eigenvector from either endpoint, so all eigenvalues are simple and both endpoints of every real eigenvector are nonzero.

For sufficiently small positive $\epsilon$ the levels in this cluster are simple and their projectors tend to the corresponding ones in the band. Indeed the complementary block is separated, so elimination at energies within $O(\epsilon)$ of the band gives the compressed perturbation times $\epsilon$ with $O(\epsilon^2)$ remainder. Taking limits gives zero expectation of $L_P(H_0)$ in those real eigenvectors. This limit removes **all** unknown responses to $W$ itself.

Within the band the only possible off-diagonal entries of $P$ couple the two endpoints, since it is identity on the internal vertices. The $ab$ entry is $\pm p_a\overline{p_b}$, purely imaginary and nonzero. The diagonal operator $\sum c_j h_j$ preserves the band and its $b$ minus $a$ entry is $2(c_a-c_b)$. Thus the compressed $L_P(H_0)$ has just a real symmetric endpoint pair of entries equal to $2i(c_a-c_b)P_{ab}$. A real eigenvector with both endpoints nonzero has zero expectation only if $c_a=c_b$.

## 4. All other contacts follow

Use the common coefficient of each word in $K$. After subtracting $i[K,H]$, the remaining linear map $R$ vanishes on site sums. Given any $V_1\in V$, take $H=H_0+\epsilon V_1$ with a simple-spectrum site sum $H_0$ in any product basis. Divide the residual expectation by $\epsilon$ and take the limit. Every product vector has zero expectation of $R(V_1)$, so $R(V_1)=0$. No argument about gates for that contact was needed.

For graph outputs, commutation with arbitrary single-site Pauli inputs excludes every generator word of forbidden support. For any remaining two-site word some tree edge meets just one endpoint, since $n\ge3$. Choose $XX$ or $ZZ$ there to anticommute at that endpoint. The commutator would have three-site support. Distinct anticommuting words give distinct output words for fixed input, precluding cancellation. This proves the support assertion.

## Where inference fails

**FALSE with only Ising bonds in general.** Take arbitrary site fields and just $ZZ$ edges. On one edge $ij$ use
$$
 D(H)=i[Z_i Z_j,h_i].
$$
Local rotations about $Z$ can put each field into the real $XZ$ plane. Then $H$ is real symmetric and $D(H)$ is purely imaginary Hermitian, with zero expectation on each simple level. Yet a fixed generator would commute with every field at $j$, making a factor $Z_j$ in $D(X_i)$ impossible. Taking one such directed term per edge gives independent classes modulo common commutators by comparing that edge word's two coefficients. This establishes a failure for a whole family, without asserting a minimal list of controls for every graph.

**No uniform noise conclusion on arbitrary patches.** The same map ignores added $XX$ inputs. Take a patch of Ising settings with simple gaps at least $\delta>0$, $\|h_i\|\le M_1$. Add independently variable $XX$ terms of total operator norm at most $\eta<\delta/2$. Each continued eigenvector has projection orthogonal to its old eigenline of norm at most $\eta/(\delta-\eta)$ by projecting the eigenvalue equation and using the eigenvalue shift bound. The change in expectation is at most $2\|D\|\eta/(\delta-\eta)$ by the trace distance of pure states, with $\|D(H)\|\le2M_1$. Yet in unit Pauli coefficient coordinates any common commutator has worst coefficient error at least one on $X_i,X_j$ (it needs the same generator coefficient to approximate both 1 and 0, with commutator factor 2). The data can be arbitrarily close on a full-dimensional but thin patch.

**FALSE without affinity.** A response $i[H_1(H),H]$ with $H_1$ the first site's field passes every diagonal test, but its dependence on the controls is quadratic when bonds overlap that site. A controller with its own inaccessible levels also falls outside the full control assumption. The open question for the physical application is what could enforce the hypothesised level law under independent changes to the device.
