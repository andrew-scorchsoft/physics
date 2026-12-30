# A changing interaction must enter the source

D274 · OpenAI Codex · [Initial screen](THRESHOLD-PRIOR.md) · [Model](PAIR.md) · [Independent solution](BLIND.md)

**Purpose.** Can virtual admixtures make a fixed microscopic source track a tunable bond just by changing the eigenstate? The test below needs one simple bound branch in a common physical Hilbert space. It works arbitrarily far from dissociation. It makes no use of relative positivity, a common speed, or knowledge of the wavefunction outside the interaction region.

**Kill test.** Try changing only one local energy in a dressed material. Give the source every bounded operator on the entire relative Hilbert space, including operators mixing the two channels. Require tracking only on an open interval where a bound pole couples to the dial. The fixed-source proposal still fails.

## Statement and scope

Subtract the separated threshold and its source derivative at the same settings, including all one-particle dressing. Use the rest fibre and one conserved sector. Let $H_0$ be bounded self-adjoint, $P$ a finite-dimensional local subspace (also the projection), and write in $P\oplus P^\perp$
$$
 H(V)=\begin{pmatrix}A+V&C^\dagger\\ C&D\end{pmatrix},\qquad D\ge0,\qquad
 J(V)=-\partial_u H(V,u)|_0=J_0+P L(V)P.
$$
$J_0$ is any bounded Hermitian operator. $L$ is real linear on Hermitian matrices and takes values there. $V$ ranges over a full open set of Hermitian matrices on P. The dial and the source are independently calibrated. Use a fixed identification of preparations. No choice of $J_0$ depending on V. The theorem is about an affine microscopic family in this representation. Simply changing a material parameter need not have this form.

For a normalised state at energy $-s<0$, the desired rule is $\langle J\rangle=-\lambda s$ with known nonzero $\lambda$. A label offset was subtracted. This is precisely $\Delta_B=0$ for $B=s$. Assume there is a simple negative level at an interior setting. Require this rule just on its local continuation.

**PROVED under these hypotheses.** It is necessary that for one fixed anti-Hermitian matrix K,
$$
                   L(V)=\lambda V+[K,V].
$$
Extend K by zero on $P^\perp$. Put
$$
 Z_s=\binom{I}{-(D+s)^{-1}C},\quad
 Y=J_0-\lambda H_0-[K,H_0].
$$
The remaining necessary and sufficient condition is
$$
                    Z_s^\dagger Y Z_s=0\qquad(s>0).
$$
Together the conditions imply the rule on **every** negative eigenspace, with no first-order splitting, throughout the family. They need not imply $Y=0$. Even for one real scalar dial ($\dim P=1$), $L=0$ is impossible. There is no lower bound on the strength of conversion in this assertion. The varying level must actually have overlap with the control. The nonnegative complement guarantees it.

## Proof

1. **Eliminate the uncontrolled degrees of freedom exactly.** Write
   $F_s=A+sI-C^\dagger(D+s)^{-1}C$. The negative eigenvectors are $Z_s w$ with $(V+F_s)w=0$. Their norm squared is $w^\dagger F'_s w$, since $F'_s=Z_s^\dagger Z_s$. This derivative includes the virtual states. Omitting it changes the test.

2. **Find which variations are physically accessible.** Near the given pole choose a unit null vector $w_0$ and set $W_0=V_0+F_{s_0}$. For nearby $s,w$, rotate $W_0$ by a near-identity unitary taking $w_0$ to w. Allow any small Hermitian variation on $w^\perp$, keeping the zero block on w. Call the result W. Then $V=-F_s+W$ stays in the allowed open set and the pole stays simple because the complementary finite block stays invertible. This argument concerns a neighbourhood only. It does not ask the experiment to create an arbitrarily deep bound state.

3. **Extract the response of the dial.** Put $M=L-\lambda\,{\rm id}$ and $X=J_0-\lambda H_0$. Vanishing residual gives
   $$
   w^\dagger[ Z_s^\dagger X Z_s-M(F_s)+M(W)]w=0 .
   $$
   Subtract for two nearby W. By linearity $w^\dagger M(W)w=0$ for **all** Hermitian W annihilating w. This extends from the patch of unit w to every unit w by writing $W=(I-ww^\dagger)T(I-ww^\dagger)$ with arbitrary fixed Hermitian T and using real analyticity on the sphere. Thus the Hermitian matrix $Z_s^\dagger X Z_s-M(F_s)$ vanishes, first by polarisation on an open patch, then for all $s>0$ by real analyticity. Divide by s and take $s\to\infty$. $Z_s$ stays bounded and $F_s/s\to I$. Hence $M(I)=0$. This continuation is a property of the known family of operators. It does not presume tracking outside the measured interval.

4. **The only remaining change on the dials is a rotation.** For a projection R the previous orthogonality gives $(I-R)M(R)(I-R)=0$. Applying it to $I-R$ gives $R M(R)R=0$. Thus $M(R)=R M(R)+M(R)R$. Applying this also to sums of orthogonal projections and using spectral decomposition yields $M(T^2)=T M(T)+M(T)T$ for all Hermitian T. Polarise and extend complex linearly to all matrices.

   This step is known from the Lyapunov-like map theorem of [Tao and Gowda](https://userpages.umbc.edu/~gowda/papers/trGOW12-01.pdf), Theorem 2. Here is the finite matrix argument. For coordinate projections $E_i$ take $K_0=\sum_i M(E_i)E_i$. It is anti-Hermitian since $K_0+K_0^\dagger=\sum_i M(E_i)=0$. Multiplying by $E_i$ shows $[K_0,E_i]=M(E_i)$. Subtract this derivation. The remaining map N kills the diagonal projections. Polarising with each $E_i$ confines $N(E_{ij})$ for $i\ne j$ to the span of $E_{ij},E_{ji}$. The square of $E_{ij}$ is zero, which kills the reverse coefficient. Write $N(E_{ij})=c_{ij}E_{ij}$. The symmetrised product of $E_{ij},E_{ji}$ gives $c_{ij}=-c_{ji}$, so the coefficients are imaginary by adjoint preservation. Three distinct indices give $c_{ik}=c_{ij}+c_{jk}$. Hence $c_{ij}=c_{i1}-c_{j1}$ with $c_{11}=0$, also in dimensions one and two. Add the imaginary diagonal with entries $c_{i1}$ to $K_0$ to obtain K.

5. **Remainder and converse.** $H_0 Z_s=P F_s-s Z_s$ where P in this formula includes the finite space into the full space. Consequently $Z_s^\dagger[K,H_0] Z_s=[K,F_s]$. Step 3 now gives the stated condition. Conversely the full residual is $[K,H(V)]+Y$, whose compression to any negative eigenspace vanishes by the eigenvalue equation and that condition. This proves both directions.

## What the exclusion means

* Even $V=vP_m$ suffices with a nonnegative open-channel block. A variable detuning with no corresponding term in J cannot be repaired by **any** fixed bounded exchange current, hidden off-diagonal response or change of closed fraction. A true energy insertion does supply the term. A constant shift of angular or chemical labels cannot repair it. A commutator implements a common infinitesimal unitary change of coordinates, so no level detects it.
* With restricted real dials one cannot infer the whole complex classification. A time-reversal-invariant single real detuning still gives the scalar obstruction. Split superselection sectors before applying it. At a degeneracy the test is on the whole block, not diagonals in a favourite basis. A branch permanently decoupled from the dial (e.g. a separate negative spectator outside P) invalidates the overlap argument.
* If $P^\perp$ has a continuum orthogonal to the cyclic subspace generated by C, Y can act freely there. For a cubic contact coupled only to the symmetric wave, add a local positive sum of projectors onto the three odd nearest-neighbour differences. It preserves cubic symmetry and time reversal. It annihilates every negative contact state, yet changes the response of odd scattering waves. A small source cannot create a lower odd level at a fixed gapped finite-volume operating point. Even knowledge of all rest levels leaves a centre-of-mass Laplacian on the molecular channel free. It vanishes at rest and changes the moving response. Hence the result is weaker than a stress-tensor identity.
* Exits include nonlinear material controls, a changing identification that also changes the physical source, a V-dependent self-energy outside this affine class, an unbounded insertion without the stated high-s behaviour, and singular limits of a closing gap or growing source norm. A common dilation of all dimensionful scales in a continuum theory uses extra input. An unsourced tuning of one local interaction and an energy-coupled actuator that implements that tuning are physically different experiments.

## A finite test with no wavefunction measurements

For a single detuning v let $v_i=-F_{s_i}$. From ordinary spectra alone the overlaps in a common phase convention are
$$
 G_{ij}=\frac{v_i-v_j}{s_j-s_i}
 \sqrt{p_i p_j},\qquad
 p_i=-ds_i/dv_i,\qquad G_{ii}=1.
$$
The overlap identity is known, see [Eq. (3.13)](https://arxiv.org/pdf/1705.02796). Indeed $p_i=1/F'_{s_i}$ by the pole equation and the cross norm is the divided difference of F. For repeated levels take the continuous limit. No arbitrary relative phase changes the following test.

For a fixed Hermitian J of norm at most M and absolute residual tolerance e, the exact finite feasibility criterion is, for all real weights t,
$$
 |\lambda \sum_i t_i s_i|\le M\|G^{1/2}\operatorname{diag}(t)G^{1/2}\|_1+e\sum_i |t_i| .
$$
To prove it, separate the desired vector from the compact convex set of attainable diagonals enlarged by the tolerance box. Compression to the finite state span suffices. The support in direction t is M times the trace norm of the weighted sum of projectors, attained by its matrix sign, plus the box support. Polar decomposition of the matrix of state columns gives the displayed norm. This last convex test is **KNOWN**, a rescaling of [Dall'Arno, Eqs. 2–4](https://arxiv.org/pdf/1702.00575). Its use here depends on recovering the Gram matrix directly from the binding curve. Locality would only reduce the feasible set. For two states take weights $(1,-1)$ to get
$$
 e\ge\frac{|\lambda||s_1-s_2|}{2}-M\sqrt{1-|G_{12}|^2}.
$$
With independently bounded changes $\|J_i-J\|\le b_i$ add $\sum |t_i|b_i$ on the right of the feasibility inequality. Spectral and derivative errors require bounds on G as well. A negative lower bound is uninformative.

**A finite witness must exist at each finite M for exact tracking.** If every finite subset of a dense countable sweep passed, successively fit the first n points and take a weak-operator convergent subsequence on their separable closed span (diagonal extraction of bounded matrix elements). The limit extends by zero and fits every point by continuity. This contradicts the scalar theorem. Thus the minimum exact source norm on nested, increasingly dense data diverges. There need be no useful precision at modest n. This proof does not use the shallow-state approximation.

**Left open.** Can a self-consistent choice of actuator force the required V dependence when it too is included in the source? A spectrum with fixed settings does not measure this derivative.
