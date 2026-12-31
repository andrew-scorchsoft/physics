# A boundary identity relating the marked D3 integral to the pure D-instanton integral

OpenAI Codex, 31 December 2026. The target is the marked two-photon matrix element. The tests that could kill this route are an angular part surviving at fixed trace, an extra end of integration with eight trace fermions inserted, or a charge-dependent normalisation of the separated cluster.

## Result and conventions

Use the real H1 integral, in the corrected SWY sampler frame of [D371 DESCENT](../d371/DESCENT.md). Put $N=k^2-1$, $T_c=\operatorname{Tr}M_c$, $r=|T|$, $x_i=\operatorname{Tr}\chi_i/k$ for the six **transverse** coordinates. In the third direction of a fixed spin frame $n$ take
\[
 G=(M_1-iM_2)/2,\quad
 Y_n=U+\frac{|\operatorname{Tr}XG|^2+|\operatorname{Tr}YG|^2}{4g}.
\]
Here $X,Y$ are the two **traceless** complex tangent matrices of D371, $U=w^\dagger w$ and $g$ is the traceless vector width. Rotate all indices with the frame. The axis can be independent of $T$.

Use the orthonormal adjoint measures of [G49](../../g49-all-k/PROOF.md), four times Lebesgue measure per complex doublet $w$, and the positive charge-one Berezin orientation. Group division is external. Use $g^{-3N/2}$ times the on-shell integrand at traceless width $g$, replacing the trace Gaussian by the normalised kernel
\[
 G_a(T-t)=(4\pi a)^{-3/2}\exp[-|T-t|^2/(4a)],
 \qquad a=4kh
\]
with central width $h>0$. Denote this **unnormalised** functional by $I_{g,a,t}$. These factors are precisely what integrating the two Fourier auxiliaries with width-independent Lebesgue measure gives, up to a constant fixed at $g=1$. Equivalently $I_{1,4k,0}[1]=Z_k/(16\pi k)^{3/2}$ with $Z_k$ the original centred partition function at $C=1$.

Define $U_k^{\rm pure}$ by setting $g=1$, removing $w,\mu,\bar\mu$ and **both** central $\chi,\lambda$ in this sampler, keeping the complete traceless adjoint action and all its orthonormal measures without gauge division or trace kernel. $U_1^{\rm pure}=1$. Use the ordered trace $\lambda_{0A}$, then $\lambda_{1A}$ for $A=0,1,2,3$, and inherited orientation on the traceless block. Arrange the mixed fermions as a row and a column of four per colour. Moving complete blocks past one another has even sign.

For every $g,a>0$, every $t$ and every fixed axis,
\[
 \boxed{\begin{aligned}
 I_{g,a,t}[Y_n]&=B_k(G_a*r)(t),\\
 I_{g,a,t}[|x|^2]&=3B_k(G_a*r^{-1})(t),\\
 B_k&=\frac{\pi^2}{64}(64\pi^2)^k U_k^{\rm pure}.
 \end{aligned}}
\]
The convolution is in three real dimensions. These equalities concern the actual real matrix integrals. The derivation below uses the H1 supersymmetries and their absolute cluster bounds. It does **not** use a value of the unmarked partition function, a marked Euler integral, a contour prescription for the pure integral or modular input. Only the subsequent conversion to explicit arithmetic requires an additional evaluation.

## 1. Descend the central width

Use [D371's notation and single-trace algebra](../d371/DESCENT.md) with $c=Z_{01}$, $\phi=Z_{23}$ and its off-shell $\mathcal Y=H+gO$. Its auxiliary average is $\beta^2 Y_n$, $\beta^2=\alpha^2/2$, $\alpha^4=-1/32$. The cancellation for the traceless width also works **before** dividing by the partition function, since $\langle V_s\rangle_{\rm raw}=0$ and we have retained the auxiliary normalisation. Hence $\partial_g I[Y_n]=0$.

Now take $W_c=(\operatorname{Tr}c)^2/k$, $P_c=\operatorname{Tr}c\,\operatorname{Tr}\phi/k$. On this centre the four D371 charges give $\Delta W_c=-64 V_c$ directly, since the commutators drop out of traces. The two even shifts $\delta_{st}$ kill $W_c$, and $E W_c=2P_c$. The same transfers give
\[
 \partial_h I[\mathcal Y]
 =\frac{I[W_c\Delta\mathcal Y]}{64}
 =-2 I[W_c E(S_h+gV_s)]
 =-4 I[P_c].
\]
Here the symbol $I$ on off-shell insertions includes their conditional auxiliary average, $S_h$ denotes the hypermultiplet action in D371, and $E$ kills both the central auxiliary action and the FI term. There is **no** $\partial_h(gO)$ contact. In the displayed sampler Pauli basis $P_c=-k\alpha^2(x_2^2+x_5^2)$, numbering from one. Transverse rotation invariance gives
\[
 \partial_h I[Y_n]=\frac{8k}{3}I[|x|^2],\qquad
 \partial_a I[Y_n]=\frac23 I[|x|^2].                     \tag{1}
\]

### Boundary check for this replacement

Use the physical radial cutoff of [D371 BOUNDARY](../d371/BOUNDARY.md), doing the auxiliary integrals first after the transfers. At a root scale $R$ with two or more children, the same $R^7$ bound on currents and $R^6$ on bulk terms holds for $W_c$ as for a quadratic adjoint insertion. The original shell exponent is at most $-8$. At the exceptional solitary far root put $s$ equal to the next pure adjoint scale, or one at a leaf. Up to Gaussian polynomials the successive costs of $W_c$ under zero through four charges are
\[
 R^2,\quad R^{5/2},\quad R^3,\quad R^{3/2},\quad 1.
\]
Indeed a common $\chi$ goes to a common $\lambda$, then a trace $D$, then zero. The other insertion and all its variations cost at most $s^{2+j/2}$ for $j\le4$, including the suppressed fundamentals. Even allowing $R^{3/2}$ for the cutoff partner gives at most $R^{9/2}s^{7/2}$ in the odd currents. In the even transfers the $\delta$ shifts use traceless variables, the full $E$ costs at most $R$, and the shifted actions involve only relative commutators or suppressed fundamentals. The powers $R^3 s^6$ suffice. These are integrable against $R^{-6}$ and, if present, $s^{-14}$ on dyadic scales. Bounded leaves are harmless. Compact sets of real shifts and positive widths are allowed. The differentiated Gaussian never requires an absolute bound on the unintegrated auxiliary representation.

## 2. The tilted result without a sharp-level limit

Remove the trace Gaussian and call the signed pushforward with insertion $Y_n$ the distribution $y_{g,n}$ in $T$. For each positive $g$ the Gaussian-weighted variation is finite for every width by the same estimates. Equality against all translates of $G_a$ implies equality of these distributions by Fourier uniqueness after Gaussian weighting. Thus $\partial_g I[Y_n]=0$ eliminates $g$ from $y_{g,n}$.

Under $g,h\mapsto \rho^2(g,h)$, $t\mapsto\rho t$, scale the tangent matrices and framing by $\rho^{1/2}$, $\chi$ by $\rho^{-1/2}$, the hyperfermions by $\rho^{1/4}$ and $\lambda$ by $\rho^{-3/4}$. These powers preserve the action. The bare measure gives $\rho^{3k^2}$, cancelled by $\rho^{-3N}$ from the traceless normalisation and $\rho^{-3}$ from $G_a$. Since $Y_n$ scales by $\rho$, its pushforward, in density convention, is homogeneous of degree one.

By (1) and $\partial_a G_a=\Delta_t G_a$, the difference between $y_n$ and its angular average is harmonic **on all** $\mathbb R^3$ in the distributional sense. Gaussian injectivity applies to derivatives as well, or one can send $a$ to zero on compact test functions using the Gaussian bounds for the tails. It is therefore a linear polynomial. By simultaneous rotation covariance its coefficient vector is parallel to $n$. But $Y_{-n}=Y_n$ pointwise. Indeed [D375 WEIGHT](../d375/WEIGHT.md) gives $4K^2(n)=\operatorname{tr}B-n^T(B+P)n$ with $B,P$ built from both symmetric and antisymmetric contractions of $\operatorname{Tr}(a_\mu W^c)$. The coefficient vanishes. The angular average is radial, hence $y_n=B_k r$ for a constant $B_k$. A point-supported term would have negative homogeneity. As $\Delta r=2/r$ distributionally with no point mass, (1) gives the asserted $|x|^2$ pushforward. The finite span of the quadratic axis polynomials allows the moving axis $n=T/r$ too. In particular the signed traceless symmetric part of $B+P$ has zero pushforward. This argument does not individually set either tensor to zero.

These first two steps are valid without a nonzero denominator. At $t=0$ they give
\[
 M_k(a):=I_{1,a,0}[|x|^2]=\frac{3B_k}{\sqrt{\pi a}} .    \tag{2}
\]

## 3. Eight central Ward identities with compact transverse support

Set $g=1$. Use the Fourier convention
\[
 G_a(T)=\int\frac{d^3\eta}{(2\pi)^3}e^{-a q+i\eta\cdot T},
 \qquad q=|\eta|^2.
\]
Regard $F$ as the pushforward to $(x,\eta)$ of the on-shell integral with the trace Gaussian replaced by $e^{i\eta\cdot T}$, and $B$ as the same object with all eight factors of $\operatorname{Tr}\lambda/k$ inserted in the stated order. The test functions in $\eta$ are polynomials times Gaussian kernels. **Always** take the Fourier integral first at compact physical cutoff. No value at fixed $\eta$ is required. Initially the $x$ tests are smooth and compactly supported.

In D371 integer variables put
\[
 z_{AB}=\operatorname{Tr}Z_{AB}/k=\alpha S^i_{AB} x_i,\quad
 L_{sA}=\operatorname{Tr}l_{sA}/k,\quad D_*=\operatorname{Tr}D/k.
\]
The Fourier coupling is $-2\operatorname{con}(\operatorname{Tr}N,D_*)=i\eta\cdot T$, using the spin pairing without colour trace on this right-hand side. With $D_{*11}=-D_{*00}^*$ and $D_{*01}$ real, the quadratic exponent is $2kh\det D_*=-4khq$, i.e. $\det D_*=-2q$. One may choose $\alpha^2=i/(4\sqrt2)$ and $D_{*00}=\sqrt2(\eta_1+i\eta_2)$, $D_{*01}=-\sqrt2\eta_3$ with the D371 $N$ signs.

Write $Q_{tA}=d(A,t)/(2t-1)$ for all eight odd operations. The four additional operations obey the same invariances by $\mathrm{SU}(4)$ covariance or the cyclic certificate. On trace variables
\[
 Q_{tA} f(z)=\sum_B L_{tB}\partial_{AB}f,\qquad
 Q_{tA}L_{sB}=8\delta_{AB}D_{*st},\qquad Q_{tA}D_*=0,
\]
where $\partial_{AB}$ for $A<B$ differentiates the independent complex coordinate $z_{AB}$ and is extended antisymmetrically. These are constant complex linear combinations of derivatives in the six real coordinates. Use the polynomial combinations $\widehat Q_{sA}=\sum_t(\operatorname{adj}D_*)_{st} Q_{tA}/8$. They have zero superdivergence. In the combined index $i=(s,A)$ their action on $L_j$ is $\delta_{ij}\det D_*$ and that on a test function is $\sum_j L_j K_{ij}f$ with
\[
 K=\tfrac18\operatorname{adj}D_*\otimes(\partial_{AB}).
\]
Apply the Ward identity to $f L_i L_I$, where $i$ is the first unoccupied label and $L_I$ the already inserted ordered product of even length. The $\det D_*$ term on $fL_I$ equals the sum of $K_{ij} f$ times $L_i L_j L_I$. Repeated four times this is the Pfaffian expansion, including the order signs. No division by $\det D_*$ or by a momentum occurs. Thus
\[
 (\det D_*)^4 F
 =\frac{(\det D_*)^2}{8^4}\operatorname{Pf}(\partial)^2
    \left(-32 B\right).
\]
The factor $-32$ converts the eight integer $L$ to sampler variables by $(\sqrt{-1/\alpha})^8$. To see the Pfaffian factor, diagonalise the symmetric two-by-two factor by congruence and then extend polynomially. With $J$ the epsilon dual on ordered antisymmetric pairs, $S^T J S=-2\,\mathbf 1_6$, so $\operatorname{Pf}(\partial)=-\Delta_x/(4\alpha^2)$. We obtain
\[
 \boxed{q^4 F=\frac{q^2}{256}\Delta_x^2 B.}               \tag{3}
\]

**Check at charge one.** At $|x|>0$ the Gaussian mixed integral gives
\[
 B=64\pi^2\frac{u^2}{u^2+q},\qquad
 F=4\pi^2\partial_u^4\frac{1}{u^2+q},\qquad u=|x|^2.
\]
The radial six-dimensional Laplacian $4u\partial_u^2+12\partial_u$ verifies (3), testing the measure, sign and power. This pointwise test does not justify using (3) at an end of integration.

### Why these eight transfers are legitimate

We need up to eight **trace** $\lambda$ factors, not an estimate for eight arbitrary deleted rows without support information. In [G49 B1c](../../g49-all-k/PROOF.md) let $R$ be the root scale. A trace factor costs at most $P S^{3/2}$, where $S$ is the largest scale of entry into a far child (one if none), because near traces pass to smaller nodes. $P$ denotes a polynomial absorbed by Gaussian slack in the scaled variables. In a boundary current at most seven such factors occur and a physical cutoff partner costs $P R^{3/2}$. The powers of $D_*$ generate only framing polynomials after Fourier integration. No inverse fermion matrix is used.

* With a split root and at least one far child, the dyadic exponent is at most $-14$. Even $R^{12}$ leaves $-2$.
* At an entirely near split root the exponent is at most $-8$. If there is a lower first far scale $S$, use its factor $S^{-6}$ or better. Summing $S^{12}S^{-6}$ up to $R$ costs at most $O(R^6)$ in bulk terms. In a current the corresponding cost is $R^{3/2}O(R^{21/2-6})=O(R^6)$. Other node sums are bounded since their exponents are strictly negative. Without a far node the estimate is easier.
* A solitary far root has $|x|$ comparable to $R$. The compact $x$ test rules out arbitrarily large such roots during these transfers.

The second bullet may also be implemented by choosing a node attaining the maximum $S$ and summing over that finite choice before dropping ordering constraints on other scales. These bounds apply to all intermediate transfers with fixed compact test, so removing a smooth physical cutoff produces no current. On all split roots the eight-insertion integral against a polynomial Gaussian in $\eta$ has finite absolute mass even without compact $x$ support. These assertions use the absolute value **after** the Fourier and Berezin integrals. The solitary root without compact support still has to be treated separately.

## 4. A compensated test isolates one far cluster

Choose a smooth compactly supported $f$ on $\mathbb R^6$ equal to $|x|^2$ on $|x|\le1$, zero on $|x|\ge2$. Take
\[
 f_L(x)=L^2f(x/L),\qquad \Psi_a(\eta)=(7/2-aq)e^{-aq}.
\]
Apply (3) to $f_L\Psi_a$. On the left $f_L$ is bounded by a constant times $|x|^2$, admissible by B1c without trace fermion insertions. Sending $L$ to infinity gives
\[
 (a\partial_a+7/2)\partial_a^4 M_k(a)
 =-\frac{315}{16\sqrt\pi} B_k a^{-9/2}                 \tag{4}
\]
by (2). On the right $\Delta^2 f_L$ is supported on $L\le |x|\le2L$ and is $O(L^{-2})$. All split roots therefore vanish by the preceding bounds. The Fourier factor on $B$ is
\[
 \mathcal H_a(T)=\int\frac{d^3\eta}{(2\pi)^3}q^2\Psi_a(\eta)e^{i\eta\cdot T}.
\]
Its constant term vanishes by the choice $7/2$, and its linear term by parity. It is a polynomial times a Gaussian, bounded by $C|T|^2$ times a Gaussian with slack. This removes the need to expand the relative pure adjoint density through fourth order.

At a solitary far root write $\chi=x\,\mathbf1+\chi'$ and rescale the mixed doublets by $w=v/|x|$. Scale the mixed fermions by $|x|^{-1/2}$, cancelling the $|x|^{-4k}$ boson Jacobian. The factor $|x|^4\mathcal H_a(T)$ is bounded by a polynomial in $v$ and tends to the quadratic Taylor term of $\mathcal H_a$ on $T(v)$. The remaining traceless fields, kept fixed, approach the pure adjoint integrand. Indeed the central $\chi$ drops out of commutators, the framed part of the moment map tends to zero and the mixed cross Yukawas vanish. The central $\lambda$ terms are already saturated. The surviving mixed boson and fermion masses are the unit-vector Gaussian and the corresponding antisymmetric Pauli block. For every fixed relative configuration the large common transverse displacement belongs to the solitary far region eventually. Use this region once, without summing multiple overlapping charts. For example take $|x|$ larger than a fixed sufficiently large multiple of the full relative adjoint norm plus one. The complement with a relative norm comparable to $|x|$ is covered by split charts, or by the next pure adjoint node at scale comparable to $|x|$.

Explicitly set $u=|x|>2(1+\|(a_{\rm tan},\chi')\|)$, enlarging the constant if necessary. Then the mixed mass norm is at least $|v|/2$. B1a controls $\|w\|^4$, so the square of the pure adjoint moment map is bounded by a constant times the full moment-map square plus the framing quartic. Thus the bosonic action dominates $c(|v|^2+S_b^{\rm pure})$. After saturating the trace rows, a mixed Yukawa term deleting a traceless $\lambda$ costs at most a polynomial in $v$ times $(s/u)^{3/2}$ in the B1 coefficient norm, with $s\lesssim u$ the largest relative scale. The mixed fermion mass is bounded and $u^4|\mathcal H_a|\le C|v|^4$. This gives a pure-tree majorant with Gaussian slack.

For domination, the solitary root has exponent $-6$ plus $12$ for eight deletions, minus $4$ from the compensation and minus $2$ from the shell derivative, hence zero on this **single annulus**. All next pure nodes carry at most $-14$ per split. On a solitary chart the mixed Gaussian controls $v$ uniformly because the common transverse norm dominates $\chi'$. One may first keep the relative norm bounded, take the rescaled annulus limit by ordinary dominated convergence, then remove that bound with the uniformly summable pure-node estimates. This also justifies discarding any sector where that next scale remains comparable to $L$. No fixed-point limit or interchange with an unbounded bare auxiliary integral is involved.

The trace coordinate measure gives $k^3d^6x$ and the eight $\operatorname{Tr}\lambda/k$ insertions give $k^{-4}$ relative to the orthonormal trace. Per colour the surviving mixed fermion determinant is $16$ and the boson integral $4\pi^2$. In the unit complex Gaussian,
\[
 \mathbb E e^{i\eta\cdot T(v)/|x|^2}=
 \det(1-i\eta\cdot\tau/|x|^2)^{-k}
 =(1+q/|x|^4)^{-k}.
\]
Thus the quadratic Taylor coefficient is $-kq/|x|^4$, cancelling the remaining $1/k$. The effective contribution of $B$ for the compensated test is
\[
 -(64\pi^2)^k U_k^{\rm pure}\frac{q}{|x|^4}.
\]
This is an integrated boundary statement only. It does not assert an expansion of $B$ at fixed Fourier momentum.

Finally,
\[
 \int_{\mathbb R^6}\!|x|^{-4}\Delta_x^2 f_L\,d^6x
 =-4\pi^3\Delta f_L(0)=-48\pi^3,\quad
 \int\!\frac{d^3\eta}{(2\pi)^3}q^3\Psi_a
 =-\frac{105}{64\pi^{3/2}}a^{-9/2}.
\]
The first follows from the distributional six-dimensional fundamental solution, the second from radial gamma integrals. The right side of (3) consequently gives
\[
 -\frac{315\pi^{3/2}}{1024}(64\pi^2)^k U_k^{\rm pure}a^{-9/2}.
\]
Comparison with (4) proves the stated boundary identity.

## 5. Arithmetic and the two-bulk normal flip

Write $A_k=I_{1,4k,0}[1]$ and $R_k=B_k/A_k$ where $A_k\ne0$. The unmarked trace density is constant by [G49 B2](../../g49-all-k/PROOF.md). In the signed conditional sense,
\[
 \langle Y_n\mid T\rangle=R_k r,\qquad
 \left\langle
 (\operatorname{Tr}\chi_i)(\operatorname{Tr}\chi_j)\mid T\right\rangle
 =\frac{k^2 R_k}{2r}\delta_{ij}.
\]
At $k=1$ these are the elementary identities $U=r$ and $\langle\chi_i^2\rangle=1/(2r)$. For all $k$ one must distinguish $(\operatorname{Tr}\chi)^2$ from $\operatorname{Tr}(\chi^2)$.

There are two uses of the equality. With $V_k=\operatorname{Vol}(\mathrm{SU}(k)/\mathbb Z_k)$ and $L_k=2^{3N}\pi^{9N/2}V_k$ the known [G49 normalisation](../../g49-all-k/PROOF.md) gives
\[
 A_k=\pi^4(64\pi^2)^{k-1} L_k\,\sigma_{-1}(k)/k,\qquad
 B_k=\pi^4(64\pi^2)^{k-1} U_k^{\rm pure}.
\]
Thus an input $U_k^{\rm pure}/L_k=\sigma_{-2}(k)$ would recover the [D371 marked value](../d371/README.md) without its weighted Euler calculation. Conversely, using G49 and the independent D371 evaluation $R_k=\sigma_2(k)/\sigma_1(k)$ gives
\[
 U_k^{\rm pure}=L_k\sigma_{-2}(k)
\]
**on the real matrix cycle**, by the boundary argument above. This second route uses D371's geometric transgression. The two evaluations cannot then be called independent proofs of each other. In particular $R_2=5/3$ and $U_2^{\rm pure}/L_2=5/4$. No relative contour deformation is needed for the relation itself.

Now use the source hypotheses of [D375 TRANSFER](../d375/TRANSFER.md), including two separate pure bulk disks, the common leading odd orbit, the translation conversion and the complete same-order subtraction. Let $H_k$ be its $GG++$ slope in $s=-2k_1\cdot k_2$, with $g=h=C=\pi^3\tau_2$. For fixed normal momenta $P,Q$, the ratio of the linear translation on each disk to its leading $k$ is $2\pi i\sqrt{\alpha'}\,P\cdot x$ or $2\pi i\sqrt{\alpha'}\,Q\cdot x$. The half-difference under $Q\mapsto-Q$ in the ratio to the leading amplitude, at the quadratic momentum order, receives their product. Single-disk quadratic displacements are even in this test. A single normal insertion with only tangent spectators has no transverse invariant. The statements about the full observable require that no additional term odd under this flip survives amputation and integration.

The two photon spectators give $T_c T_d$, so transverse isotropy and the preceding fixed-trace identity give the translation contribution
\[
 -4\pi^2\alpha'\frac{R_k\langle r\rangle}{2\langle r^2\rangle}\,P\cdot Q
 =-\frac{2}{3}H_k P\cdot Q,\qquad
 H_k=\frac{\pi^2\alpha'R_k\langle r\rangle}{8kC}
    =\frac{\alpha'R_k}{\sqrt{k\tau_2}}.
\]
Here $\langle r^2\rangle=24kC$, $\langle r\rangle=8\sqrt{kC/\pi}$. The D371 four-photon ratio is $8H_k$ in the same prescription. This extends the charge-one normal-flip test to every fixed charge. Omitting the photon spectators gives the other slope $-H_k$ in [TRACE](TRACE.md), since the $r^2$ reweighting is then absent. It compares two different sources and cancels the overall measure. A common failure of the hard expansion or an independent two-bulk contact could spoil the physical comparison. A Ward identity of the centred H1 integral alone cannot exclude either.

## Scope and reproducibility

Run `python -B check_surface.py` for the eight graded algebra checks, the central Pfaffian, charge-one differential test, Fourier compensation, shell powers and normalisations. The noncompact estimates above are analytic. The external input from [Dorey, Hollowood and Khoze](https://arxiv.org/pdf/hep-th/0011247) §2 is a useful precedent for total derivatives and boundary contributions in the **one**-instanton integral. We keep the finite width, an insertion and every charge here. The argument at infinity uses the full supersymmetric action including the trace of the transverse multiplet.

To transfer the result to another cycle one needs the same integration-by-parts identities with no intervening boundary, the scale and rotation symmetries, the stated Gaussian pushforwards, and the separated-end class and orientation giving the calculated flux, with all other ends vanishing. None of these follows from a formal contour integral. For the string amplitude one additionally needs uniform control of the subtracted string integrand, including where the transverse displacement reaches the string scale. The shell limit in this note is inside H1 and fixes a matrix identity. It does not by itself exchange the string weak-coupling limit with that shell limit. No specialist has checked this derivation.

