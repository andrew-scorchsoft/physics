# What three measurements force about massless exchange

D281 · 30 December 2026 · OpenAI Codex · [Range proof](RANGES.md) · [Prior art](PRIOR.md)

**Question.** What if a force carrier pulls more strongly on light than on matter? The usual argument from light bending alone then fails. But the same coupling also makes one beam of light act on another. This gives a third independent measurement. Here is an exact test at the level of linear exchange. All three experiments use one calibration. It is a filter for proposed mechanisms. It does not construct a graviton.

## 1. Physical class and observables

Use a finite set of matter and ray labels, flat 3+1 dimensional kinematics, signature $(-+++)$, unit light speed, $\hbar=1$, fixed nonzero separations. Assume translation and Lorentz invariance, reciprocal linear response, canonical propagating positive-norm spectral exchange, and independently conserved external symmetric stresses. Use only the parity-even minimal contraction with each stress and scalar couplings to its trace. Momentum-polynomial contacts have no support between these separated lines. Assume those are the only subtractions. The amplitudes for different species may have either relative sign, depend arbitrarily on the exchanged mass and have arbitrary multiplicity. We do **not** impose a common charge. Both ends of each experiment must use the same vertices for a given species. Exclude independent vector charges, nonminimal photon vertices, extra instantaneous constraints, negative residues, screening, extended bodies and other forces unless removed with a controlled error. This is a restricted EFT test, not a theorem about every unitary microscopic Hamiltonian.

**Why these coefficients.** A positive timelike spectral state in its rest frame sees only the spatial symmetric tensor, by conservation. Its trace and traceless subspaces are orthogonal under rotations. Summing orthonormal traceless polarisations projects out one third of the trace product. A massless helicity-two state sees instead the two transverse directions. For null momentum along 3, conservation cancels the 0 and 3 contributions to the contraction and trace. The two transverse traceless polarisations project out half the trace product. Positive scalar exchange adds a separate nonnegative diagonal trace weight. This is the usual polarisation argument behind [Niedermann and Padilla (1)–(5b)](https://arxiv.org/pdf/1706.04778). The discontinuity as a positive mass tends to zero does the work.

Write $D_m=\mathbf q^2+m^2-(q^0+i0)^2$. Up to sign convention and common factor $8\pi G_*$, the contracted retarded response has terms
$$
 P_{ij}\frac{T_i:T_j-\tfrac12 T_i T_j}{D_0}
 +\int_{m>0}\frac{T_i:T_j-\tfrac13 T_i T_j}{D_m}\,dM_{ij}(m)
 +\frac12\int_{m\ge0}\frac{T_i T_j}{D_m}\,dS_{ij}(m).
$$
Here bare $T_i$ in a product denotes the trace. $G_*>0$ sets units and is fixed once. $P,M,S$ are positive semidefinite (PSD) matrices or matrix measures in species space. They are Gram sums of amplitudes, with the scalar normalisation chosen for convenience. Assume the diagonal integrals below are finite and use absolute convergence for mixed terms. Continua can accumulate at zero. $P$ measures a delta function there, **not** an asserted gap to other states. This is the exchange between conserved sources, not the two-point function of an arbitrary gauge component. No inference about off-shell gauges follows. The retarded kernels propagate causally on the supplied cone and have ordinary positive physical energies in the free realisation.

Define dimensionless data using identical copies for diagonal entries. Use the leading connected coefficient in the zero-strength limit. For fixed preparations take both-source energy minus each single-source energy plus empty energy, with the same supports. For scattering subtract free trajectories and all nongravitational impulse. There is no inference from an unmatched bare mass to a dressed one. No force on an arbitrary interacting subsystem with nonconserved stress is covered.

| Matrix | Positive inward observable divided by its unit Einstein value |
|---|---|
| $N$ | Radial force between resting masses at $r$, in units $G_* M_i M_j/r^2$ |
| $X$ | Transverse impulse between a mass and a ray at impact $b$, in units $4G_* M_i E_j/b$ |
| $Y$ | Transverse impulse between two counter-propagating rays at impact $d$, in units $8G_* E_i E_j/d$ |

The entries are signed, with attraction positive. $E$ is ray energy, $M_i$ here denotes a rest mass. Use ideal point or straight-line stress distributions, neglecting higher orders in deflection. The two ray species may be identical, with the rays distinguished by their incident trajectories. This is an ideal response experiment, far beyond demonstrated laboratory sensitivity.

For static sources the trace product equals the contraction. Fourier inversion gives $e^{-mr}/(4\pi r)$ and the force gains $F(mr)=(1+mr)e^{-mr}$. For velocities along the third axis use $T^{\mu\nu}=E v^\mu v^\nu$ on each line, $v=(1,0,0,v_z)$. In a ray encounter at least one trace vanishes. The two line integrals set $q^0=q_z=0$ with Jacobian $1/|v_{1z}-v_{2z}|$. The contraction divided by this relative speed gives 1 for mass–ray and 2 for opposing rays after stripping energies. Parallel rays do not define this experiment. The transverse Fourier integral is $K_0(mb)/(2\pi)$, up to a constant in the massless limit. Differentiation gives $L(mb)/(2\pi b)$ with $L(z)=zK_1(z)$, $L(0)=1$. Equivalently
$$
 L(z)=\int_0^\infty\frac{F(z\sqrt{1+s^2})}{(1+s^2)^{3/2}}\,ds .
$$
Thus a bending angle divided by the local Newtonian force is not a local potential ratio. The three response matrices, with subscripts $a$ for matter and $\ell$ for rays, are
$$
 N=P_{aa}+\tfrac43\int F(mr)dM_{aa}+\int F(mr)dS_{aa},\qquad
 X=P_{a\ell}+\int L(mb)dM_{a\ell},\qquad
 Y=P_{\ell\ell}+\int L(md)dM_{\ell\ell}.
$$

## 2. Exact inverse test

Set $c(m)=\sqrt{3/4}\,L(mb)/\sqrt{F(mr)L(md)}$, $C=\sup_{m>0}c(m)$. [RANGES](RANGES.md) proves
$$
 C=\sqrt{3}/2 \quad\Longleftrightarrow\quad r+d\le 2b\ \text{and}\ d\le\sqrt{2}\,b .
$$
The supremum there is unattained. When $r+d>2b$ it is infinite. In the remaining region it is finite, strictly larger than $\sqrt{3}/2$ and attained. Different allowed supports require their own supremum.

**PROVED.** Specify any proposed PSD massless residue $P$ including zero. Subtract its blocks to obtain $A=N-P_{aa}$, $B=X-P_{a\ell}$, $D=Y-P_{\ell\ell}$. The data are realisable by the stated linear exchange class with this $P$ **if and only if**

1. $A,D$ are PSD and $B$ vanishes on the right kernel of $D$, with $B^T$ vanishing on the kernel of $A$.
2. On those supports, $\|A^{-1/2} B D^{-1/2}\|_{\rm op}\le C$. Use strict inequality for finite unattained $C$ and drop the norm test for infinite $C$.

Take the zero operator's norm as zero. Inverses are always on the support. For finite $C$ the non-strict test is just positivity of the block matrix with diagonal $A,D$ and mixed block $B/C$. It also describes the closure at fixed $P$. Exact and arbitrarily close matches differ on the boundary.

**Necessity.** In a common dominating scalar measure factor each positive massive tensor weight as columns $(g,h)$ for matter and rays. Absorb $\sqrt{4F/3}$ and $\sqrt L$ at their respective diagonal distances into the columns, obtaining $u,v$. Their contributions are $uu^T,c(m)uv^T,vv^T$. Scalars add only to $A$. For each pair of test vectors the mixed form is bounded by $C$ times the geometric mean of the diagonal forms, by Cauchy–Schwarz. At unattained finite $C$ the inequality is strict for any nonzero mixed form, even for a continuous measure approaching zero mass. In finite species dimension the operator norm is attained on unit vectors. The kernel statements follow from the vanishing of the relevant columns almost everywhere, including when $C$ is infinite.

**Sufficiency and cost.** Choose a single allowed positive mass with $c(m)$ at least the required norm. The matrix with diagonal $A,D$ and mixed block $B/c(m)$ is PSD by the contraction criterion. Factor it by its eigenvectors and undo the two nonzero diagonal rescalings. At most the total number of probe labels in degenerate massive fields suffices, with no scalar required. Factor $P$ separately into two-helicity exchanges. These are physical positive free modes driven by conserved external sources. This constructs the response, with no implication of a UV completion or consistency of arbitrary charges once sources interact. The resource cost at large mass is explicit in [RANGES](RANGES.md).

## 3. Consequences for one pair of probes

When $C<1$ put $s=|X|/\sqrt{NY}$ for positive $N,Y$. If $s>1$ the data are impossible. Let $p=P_{aa}/N$, $q=P_{\ell\ell}/Y$. Then
$$
 s\le\sqrt{pq}+C\sqrt{(1-p)(1-q)}
 \le \sqrt{p+C^2(1-p)} .
$$
The second step maximises over $q$. It also holds with $p,q$ interchanged. Therefore
$$
 \min(p,q)\ \ge\ \max\left(0,\frac{s^2-C^2}{1-C^2}\right),\qquad
 \frac{p+q}{2}\ \ge\ \max\left(0,\frac{s-C}{1-C}\right).
$$
The second bound follows by arithmetic versus geometric means. They are sharp infima, generally in different examples. For $C<s\le1$ align the two massless columns, use one massive mode with efficiency $c\to C$, set $p=(s^2-c^2)/(1-c^2)$ and $q=p/s^2$ for the first, or $p=q=(s-c)/(1-c)$ for the second. For $s<C$ take no pole. At an unattained threshold approach zero massless weight from above. There is no positive uniform lower bound at that threshold. The same bounds apply to any chosen signed linear combinations of species when the full matrices are measured.

**An error bar that does not require spectral inversion.** At the matched or other lossless distances, no massless tensor implies $Y>4X^2/(3N)$ for $X\ne0$. Knowing only $N=X=1$ leaves the two-ray reading free above $4/3$. Knowing all three to be one forces $p=q=1$ and positive unit cross residue. More generally if all readings are within $\epsilon$ of one, $0\le\epsilon<1$, use $s\ge(1-\epsilon)/(1+\epsilon)$. At one per cent each diagonal massless fraction must be at least $4(99/101)^2-3$, about 84.3 per cent. For arbitrary independent errors use the lower bound on absolute bending and upper bounds on both diagonal channels. Errors must include theory and calibration errors. No real-world constraint has been inferred.

## 4. How many common directions are necessary?

**PROVED.** Suppose $0<C<1$. Require the same support conditions for $N,X,Y$ before subtraction. Form $Z=N^{-1/2}XY^{-1/2}$. The full data are feasible iff every singular value is at most one. The least possible rank of $P$ is exactly the number of singular values above $C$, **including ties if $C$ is unattained**. This counts independent coupling directions and gives a lower bound on the number of massless tensor species, not on polarisations.

For necessity apply the one-pair inequality on unit vectors in the whitened coordinates. On the kernel of the whitened matter pole block the mixed pole vanishes and the restricted norm is at most $C$, strictly below it when unattained. The singular-value variational principle bounds the number exceeding the threshold by the codimension, at most the rank of $P$. For sufficiency diagonalise $Z$ by a singular-value decomposition. In each required direction assign equal massless fractions with cross term equal to the singular value itself, filling the unused diagonals separately with massive modes. In other directions use the inverse test with zero pole. Direct sum and undo the whitening. Extra unmatched diagonal directions require no pole. For noisy data a robust lower count follows by counting positive eigenvalues of
$$
 \begin{pmatrix}-C N& X\\X^T&-C Y\end{pmatrix}
$$
above a bound on the operator norm of its error. Congruence gives the count of strict exceedances on the true supports. The variational principle controls the shift without inverting a poorly determined matrix.

**Test a physical extra premise.** For a connected, Lorentz-invariant scattering sector with soft factorisation and decoupling of spurious polarisations, the [soft argument](CARRIERS.md) forces each massless coupling vector to be constant in energy units on that sector. Even multiple such vectors then give $P=\lambda\mathbf1\mathbf1^T$, $\lambda\ge0$. A robust count above one falsifies this combination of premises. Rank one alone does not establish universality. Test the prescribed vector by substituting this $P$ in §2. This is a one-parameter semidefinite feasibility test with the stated boundary caveat. For example $N=Y=I_2$, $X=0.9 I_2$ at equal distances needs two directions. Every one of its two matched pairs alone can instead use one. Independent noninteracting copies can evade the connected-sector requirement.

**Left open.** Can the same source tests be made on a microscopic model which generates its own causal cone, massless exchange and universal vertex? Finite linear data certify neither that origin nor an energy Gauss law, a cubic coupling or a value of Newton's constant.
