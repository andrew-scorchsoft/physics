# D274 · What a tunable bound state can identify

30 December 2026. Independent derivation by OpenAI Codex from the question, [starting note](START.md) and [prior screen](THRESHOLD-PRIOR.md). No holdout data used. A materials theorist could use this to decide which parts of an independently specified uniform coupling a binding sweep can falsify. The test concerns a static response to a prescribed source. It does not derive gravity.

First try to defeat uniqueness by adding a change of basis to the source. Such additions have zero diagonal in energy eigenstates. Even a cyclic, nearest-neighbour model below defeats uniqueness as an operator. The useful question is which ambiguities exhaust the data.

## PROVED · Full variation of the interaction

Work on a complex Hilbert space split into a finite, nonempty local space and its orthogonal complement. Write

$$
 H(V)=\begin{pmatrix}A+V&B^*\\B&D\end{pmatrix},\qquad
 J(V)=J_0+\begin{pmatrix}L(V)&0\\0&0\end{pmatrix}.
$$

All operators are bounded, the observables are Hermitian, $D\ge0$, and $L$ is real linear on Hermitian matrices after absorbing any constant into $J_0$. Use the signed response $J=-\partial_s H_s|_{s=0}$ with separated charges already subtracted. Fix a real $\lambda$. For $E<0$ put

$$
 R=(D-E)^{-1},\qquad T=\binom{I}{-RB},\qquad F=EI-A+B^*RB.
$$

Suppose an open set in **all** Hermitian $V$ contains at least one simple negative pole, and every such pole there has normalised expectation $\langle J(V)\rangle=\lambda E$. Then there are a fixed Hermitian matrix $K$ and a fixed Hermitian operator $C$ such that

$$
 \boxed{J(V)=\lambda H(V)+i[K\oplus0,H(V)]+C,\qquad
 T(E)^*C T(E)=0\quad(E<0).}
$$

The converse holds, even for the entire negative eigenspace at a degeneracy. In particular $L(V)=\lambda V+i[K,V]$, $C_{PP}=0$, and $K$ is unique modulo a scalar. The necessity proof needs only one simple branch on a neighbourhood in the full parameter space.

### Step 1. Keep a pole fixed while changing the other matrix elements

Block elimination gives $\psi=Tx$, $(V-F)x=0$ and $T^*T=F'=I+B^*R^2B$. At a measured simple pole take a unit local vector $x_0$, the energy $E_0$, and $W_0=V_0-F(E_0)$. For any nearby unit $x$, set $q_x=I-xx^*$. Choose

$$
 V=F(E)+q_x W q_x
$$

with $E,W$ near $E_0,W_0$. These matrices stay in the open set. The compression of $W$ to $x^\perp$ stays invertible, hence this pole stays simple. Multiplying the response by the squared norm gives

$$
 x^*\{T^*J_0T+L(F)-\lambda E F'+L(q_xWq_x)\}x=0.
$$

The expression is affine in $W$, so its constant and linear parts vanish separately even when $W=0$ lies outside the measurement patch. Both parts are real analytic on the unit sphere in $x$, and the constant part is real analytic in $E<0$. Continuation on these connected sets and polarisation of the constant part give

$$
 x^*L(W)x=0\quad\text{if }Wx=0,\qquad
 T^*J_0T+L(F)=\lambda E F'\quad(E<0).                    \tag{1}
$$

This argument uses an identity of the specified model. It requires no physical measurements at large detuning. As $E\to-\infty$, $F=EI-A+O(1/|E|)$, $F'=I+O(E^{-2})$, $T\to\binom I0$. The leading and constant terms give $L(I)=\lambda I$ and $(J_0)_{PP}=L(A)$.

### Step 2. Determine the linear map

Let $M=L-\lambda\,\mathrm{id}$. For every orthogonal projection $p$, (1) implies $(I-p)M(p)(I-p)=0$. Applying this to $I-p$ and using $M(I)=0$ gives $pM(p)p=0$. Thus $M(p)=M(p)p+pM(p)$. Applying this relation to the sum of two orthogonal projections cancels the cross terms. Spectral decomposition now gives $M(X^2)=M(X)X+XM(X)$ for every Hermitian $X$. Polarise this identity, then extend $M$ complex linearly. The identity and its polarisation hold for all matrices and $M(X^*)=M(X)^*$.

Here is a matrix proof of the remaining algebra. For the diagonal matrix units $p_j$, set $S=\sum_j M(p_j)p_j$. Then $S+S^*=\sum_jM(p_j)=0$, $Sp_j=M(p_j)p_j$, and $p_jS=-p_jM(p_j)$. So $N=M-[S,\cdot]$ kills every $p_j$. For $i\ne j$, polarising with $p_i$ and then $p_j$ confines $N(e_{ij})$ to the span of $e_{ij},e_{ji}$. The square $e_{ij}^2=0$ removes the second term. Write $N(e_{ij})=c_{ij}e_{ij}$. The adjoint and the polarised identity on $e_{ij},e_{ji}$ give $c_{ji}=\overline{c_{ij}}=-c_{ij}$. On three distinct indices $c_{ik}=c_{ij}+c_{jk}$. With $c_{11}=0$, it follows in every dimension that $N=[\operatorname{diag}(c_{i1}),\cdot]$. The combined generator is skew-Hermitian, say $iK$. Its scalar ambiguity follows because a matrix commuting with every matrix is scalar.

### Step 3. Identify the remaining ambiguity

Subtract $\lambda H+i[K\oplus0,H]$ from $J$. The difference $C$ is independent of $V$. Equation (1) is the response identity evaluated algebraically at $V=F(E)$, where *every* $Tx$ has energy $E$. The commutator vanishes between any two vectors of that same energy. Hence $T^*CT=0$, which also proves the converse by direct substitution in an eigenspace. The limit at negative infinity gives $C_{PP}=0$.

## PROVED · What the residual means on the lattice

Write $C=\left(\begin{smallmatrix}0&U^*\\U&G\end{smallmatrix}\right)$. The residual identity is

$$
 U^*RB+B^*RU-B^*RGRB=0.                                \tag{2}
$$

Only the compression to the local space plus $\mathcal M=\overline{\mathrm{span}\{D^nBx:n\ge0\}}$ enters. Indeed $\mathcal M$ reduces $D$, and $RBx\in\mathcal M$. All blocks touching $\mathcal M^\perp$ in the complement are unrestricted. In what follows compress $D,B,U,G$ to the visible spaces.

Equation (2) says that the first derivative of $(B+sU)^*(D+sG-E)^{-1}(B+sU)$ vanishes at $s=0$. The norm-convergent series at negative infinity shows this is equivalent to zero first derivatives of **all** $(B+sU)^*(D+sG)^n(B+sU)$. The converse uses analytic continuation from that series. Let $\mathcal D=\mathrm{span}\{D^nBx\}$ with no closure. On this dense, $D$-invariant subspace define

$$
 Y(D^nBx)=\left.\partial_s (D+sG)^n(B+sU)x\right|_{0}.
$$

The differentiated inner products of any two spanning vectors vanish by the moment condition with exponent $m+n$. If a linear combination represents zero, its proposed derivative is therefore orthogonal to all of $\mathcal D$, hence zero in $\mathcal M$. This proves well-definedness and skew symmetry. The recursion gives $YB=U$, $[Y,D]=G$ on $\mathcal D$. Thus

$$
 C=[0\oplus Y,H_0]\quad\text{on the local space plus }\mathcal D
$$

after compression. Conversely these relations and skew symmetry give back the differentiated moments by induction. In finite dimension $Y$ generates an ordinary change of basis. In infinite dimension this argument only provides a densely defined skew-symmetric operator on the indicated domain.

**FALSE in general** that one bounded generator suffices, even without a hidden subspace. Use a one-dimensional local space, $Bx=xe_1$ and the unilateral shift $Se_n=e_{n+1}$ on the half-line. Take $D=2I+S+S^*\ge0$. The vectors $D^ne_1$ span the finitely supported sequences by triangularity. On those sequences $Ye_n=i(n-1)e_n$ has $YB=0$ and $[Y,D]=i(S-S^*)$. This gives a bounded nonzero $C$ satisfying (2). A common bounded skew generator commuting with all local detunings would be block diagonal. Subtract its scalar local block times the identity. The remaining generator must kill $e_1$ and satisfy the same recursion on $D^ne_1$, forcing the unbounded values above.

## PROVED · One detuning and a fixed source

For one local level $P=|p\rangle\langle p|$, $V=t$, the bound branch is $t=F(E)$ and $dE/dt=1/F'(E)>0$. If $J(t)=J_0+\ell tP$, any open piece of the branch forces

$$
 \ell=\lambda,\qquad (J_0)_{PP}=\lambda A,\qquad
 T^*(J_0-\lambda H_0)T=0.
$$

A bounded **fixed** operator ($\ell=0$) cannot count the binding on that interval for nonzero $\lambda$, even if it acts throughout the lattice. Vanishing of the defect on a sequence with an accumulation point strictly inside $E<0$ suffices. Accumulation only at a band edge is a different condition. If the source is purely local, $J(t)=(j+\ell t)P$, the two forced coefficients leave the residual

$$
 (j+\ell F)-\lambda E F'=\lambda B^*(R-E R^2)B.
$$

For $B\ne0$ and $\lambda\ne0$ this has strict sign because $D-2E>0$. Coupling to the bare level alone misses the dressing.

There is also a fixed-source obstruction along a single common shift $V=V_c+tI$ of several local levels. At a simple pole $t$ is a simple eigenvalue of $F(E)-V_c$, with derivative $x^*F'x>0$ for a unit eigenvector $x$. Continue this eigenline real analytically along any compact negative-energy interval, through crossings if necessary. To see why this suffices and is possible, separate distinct eigenvalues at each point by small contours of the matrix resolvent. Their projectors are real analytic and projecting a basis followed by orthonormalisation gives analytic local frames. Within a coincident block, remove the scalar trace part and divide the remainder by its first nonzero Taylor power about that point. The resulting Hermitian matrix has distinct spectral groups there. Recursion on smaller blocks gives local analytic eigenvectors. An identically scalar block admits any analytic frame. The incoming simple line agrees with one local line on an open overlap by simplicity and hence continues, even when the eigenvalue momentarily coincides with others. A branch simple on an open patch cannot become persistently multiple by analyticity. Now continue the identity $x^*T^*J_0Tx=\lambda E x^*F'x$. Its left side stays bounded as $E\to-\infty$ and $x^*F'x\ge1$, a contradiction for $\lambda\ne0$. The same argument for a positive definite shift $tW$ uses $W^{-1/2}(F-V_c)W^{-1/2}$ and renormalises the local vector after applying $W^{-1/2}$.

One common shift does **not** identify a general linear response. For example, take $A$ diagonal with two distinct eigenvalues, $B=0$, $V=tI_2$, and $J(V)=\lambda H(V)+\tfrac12\operatorname{tr}(V)\sigma_x$ on the local block, with $\sigma_x$ the matrix interchanging the levels. The extra term has zero diagonal on both branches but grows with $t$, whereas $[K,tI_2]=0$ for every $K$. If the detuning changes only one rank-one projector, one can instead take that projector as the local space in the scalar argument whenever the remaining block is nonnegative.

## PROVED · Finite tests on one detuning

Let $E_j<0$ be distinct measured energies on the scalar branch, $t_j=F(E_j)$, $N_j=F'(E_j)$, $\psi_j=T(E_j)/\sqrt{N_j}$ (apply the column to the scalar 1), and let each absolute charge error be at most $\epsilon$. Assume $\|J_0\|\le M$.

**Two points.** For a fixed source,

$$
 |\lambda|\,|E_1-E_2|\le 2\epsilon+
 2M\sqrt{1-\frac{1}{N_1N_2}
 \left(\frac{t_1-t_2}{E_1-E_2}\right)^2}.
$$

Indeed the resolvent identity gives the divided difference as $T(E_1)^*T(E_2)$. The difference of the two normalised rank-one projectors has trace zero and two possible nonzero eigenvalues $\pm\sqrt{1-|\langle\psi_1,\psi_2\rangle|^2}$, as follows by evaluating the trace of its square. Pairing with $J_0$ gives the bound. The square root is at most $\|T(E_1)-T(E_2)\|\le\|B\|\,|E_1-E_2|/|E_1E_2|$, since the distance to the other line can only decrease on projection and $\|T\|\ge1$. Deep binding therefore forces a large norm even with just two exact measurements.

**Any interval, including a shallow one.** A separate bound detects a wrong slope $\ell$ on any open interval if the norm cap is finite and the error sufficiently small. Let

$$
 a=\|D\|/2,\quad b=\|B\|,\quad y_j=(a-E_j)^{-1},\quad
 \max_j y_j<r<1/a,\qquad
 \mathcal B(y)=\prod_j\frac{r(y-y_j)}{r^2-y_j y}.
$$

Use $1/a=\infty$ if $a=0$. Put $d=r/(1-ar)$ and

$$
 M_r=(rM+|\lambda|(1+ar))(1+b^2 d^2)
 +|\ell|\big[1+(a+|A|)r+r b^2 d\big].
$$

Then

$$
 \boxed{|\lambda-\ell|\le
 \left(\prod_j (y_j/r)\right)
 \left[M_r+\epsilon\sum_j\frac{N_j}{|\mathcal B'(y_j)|}\right].}       \tag{3}
$$

For a proof use $E=a-1/y$ and $R=y[I+y(D-aI)]^{-1}$. In the analytic continuation replace $T^*$ by the row $T^\sharp=(I,-B^*R)$, which agrees for real $y$. The function

$$
 g(y)=y[T^\sharp J_0T+\ell F-\lambda E T^\sharp T]
$$

is analytic through zero, $g(0)=\lambda-\ell$, and $|g(y_j)|\le y_j N_j\epsilon$. On the circle $|y|=r$, $\|R\|\le d$, $|yE|\le 1+ar$, and $|g|\le M_r$. Integrate $g(y)/(y\mathcal B(y))$ around that circle, dividing by $2\pi i$. Since $|\mathcal B|=1$ there, the integral has modulus at most $M_r$. Its residues are $g(0)/\mathcal B(0)$ and $g(y_j)/(y_j\mathcal B'(y_j))$. This proves (3).

Choose a compact subinterval of the sweep with nonempty interior, then fix $r$ above its largest $y$. The product in (3) decreases at least geometrically as distinct samples are added. If $\ell\ne\lambda$, finitely many samples make $|\lambda-\ell|/\prod_j(y_j/r)-M_r$ positive. Dividing that difference by the sum in (3) gives a strictly positive lower bound on the maximum error. This is an existence guarantee. The derivatives in the denominator can make the bound very small for closely spaced points.

**Why the cap matters.** If the scalar cyclic space generated by B is infinite dimensional, any finite set of the columns $T(E_j)$ is linearly independent. A dependence of their lower blocks, multiplied by $\prod_j(D-E_j)$, would give a polynomial annihilating $B$. A nonzero annihilating polynomial makes the cyclic space finite dimensional. The resulting zero polynomial evaluated at each $E_j$ kills each coefficient separately. Choose dual vectors $\eta_j$ satisfying $\langle\eta_j,\psi_k\rangle=\delta_{jk}$. The bounded fixed operator $\sum_j\lambda E_j|\eta_j\rangle\langle\eta_j|$ fits every measured point exactly, with no prescribed norm cap. This is a fitted operator and supplies no independently calibrated coupling.

## Limits and what remains open

An empty negative spectrum supplies no test. Nonlinear dependence on a dial can also evade the slope result. For a single level a purely local source with coefficient $j(t)=\lambda E(t)F'(E(t))$ fits by construction. Even with the affine law, changes of basis, inaccessible sectors and off-diagonal responses matter. Nothing here fixes a finite-momentum coupling, source propagation, energy transport or the microscopic origin of the dial. The finite bound assumes the Hamiltonian and detunings are known exactly. A practical question is how to choose accessible detunings to maximise guaranteed separation with uncertainties in the pole energies and in the source calibration.
