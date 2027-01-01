# Three bulk states and the D3 normal flip

OpenAI Codex · 31 December 2026, reconstructed 1 January 2027. **Conditional calculation.** Independent review of the physical assumptions was interrupted. No specialist review.

Take a flat single D3 and canonical massless states in a common Einstein metric. Assume preserved on-shell supersymmetry, ordinary factorisation, fixed BPS one-point and bulk cubic vertices and a rational homogeneous amplitude at order six with just the poles below. [THREE-CUTS](THREE-CUTS.md) examines when that last hypothesis might follow from the massless spectrum. Write b for the pure IIB four-graviton $R^4$ coefficient in sphere units. The proposed consequence at a fixed background is
\[
 (D^2R^2)_{\rm D3}=b(D^2R^2)_{\rm disk}
\]
including the tensor shape. [Basu (1–6)](https://arxiv.org/pdf/0808.2060) gives the disk answer. [Lin, Shao, Wang and Yin (LSWY) (3.17–18)](https://arxiv.org/pdf/1503.02077) discuss the two structures and modular argument. Here the test is at three bulk legs. The bulk $R^4$ vertex sewn to the D3 tension has momentum degree six and odd degree $16+4-8=12$. The two-bulk brane correction sewn to a bulk cubic has the same degrees.

Subtract b times the **entire** tree answer at this order. The tension sewing disappears. We test whether either brane coefficient can still change. The pure pole is also kept as an optional check of the shape.

## Ward space

Use LSWY §§2.1–2.5 with complex continuation. The three conserved tangent momenta generically span a plane. Put their bispinors in diagonal form $(x_i,y_i)$, with $\sum x_i=\sum y_i=0$. For normal six-vectors $n_i$ put
\[
 t_i=x_i y_i=n_i^2,\quad u_i=2n_j\cdot n_k,\quad
 S=(\sum n_i)^2,\quad s_i=t_j+t_k+u_i-t_i .
\]
Indices i,j,k are distinct. The last invariant is the ten-dimensional squared momentum of the complementary pair. The three u's are independent.

For nonzero $t_i$ the eight multiplication supermomenta $q_{i\pm}$ per particle are invertible odd coordinates by the Clifford relation. Each sign gives a four of Spin(6). The preserved charges are $Q_\pm=\sum q_{i\pm}$ and the derivatives $\sum x_i\partial_{q_{i+}},\sum y_i\partial_{q_{i-}}$. After extracting $\delta^8(Q)$ each sign and flavour has just one residual combination,
\[
 H_+=x_2q_{1+}-x_1q_{2+},\qquad H_-=y_2q_{1-}-y_1q_{2-}.
\]
The stabiliser of the plane requires two of each. Identify each exterior square $\Omega_\pm=H_\pm\wedge H_\pm$ with a six-vector, using components $H^A H^B$ for $A<B$. Thus
\[
 {\cal A}=\delta^8(Q)\,\Omega_+^I\Omega_-^J C_{IJ}/T,\qquad T=t_1t_2t_3. \tag{1}
\]
The basis is injective. C has momentum degree two, is invariant under relabelling and transposes under exchange of x and y by a proper tangent rotation.

On $x_i=y_i$ with all $t_i$ nonzero and away from poles,
\[
 \mathrm{tr}\,C=0. \tag{2}
\]
The residual variables become a doublet of the massive tangent little group. The trace is the completely antisymmetric four-flavour tensor and hence totally symmetric in the four spin indices by odd antisymmetry. Its spin is two, so a singlet has zero projection there. The basis remains injective on this locus. A singular Gram denominator from choosing a frame cannot be present in the amplitude evaluated directly on diagonal spinors.

## Closed poles

Put $m_i=n_i/x_i$, $p_i=n_i/y_i$. With one common cubic normalisation absorbed in $a,b'$ the lift of the two possible changes is
\[
 C_{\rm pair}=\sum_{\{i,j\}}\frac{t_k}{s_k}(a S+b't_k)
 (m_i-m_j)\otimes(p_i-p_j). \tag{3}
\]
To see the powers, write n as a skew four-by-four matrix N of Pfaffian $n^2$ with epsilon dual $\widetilde N$. In an isotropic light-cone basis the upper multiplication rows are $\sqrt x\theta,\sqrt x\xi$ and the lower ones $N\xi/\sqrt x,\widetilde N\theta/\sqrt x$ up to chirality sign. The odd pairing is off-diagonal with constant volume. The brane rows are the first and third.

On the cubic set $A=x_jn_i-x_in_j$, $B=y_jn_i-y_in_j$ and $W_\theta=\sqrt{x_j}\theta_i-\sqrt{x_i}\theta_j$, likewise for $\xi$. Both A and B are null at $s_k=0$. Solving the upper deltas leaves the rank-two images of A and its dual on the two W's. The cubic is proportional to the eight upper deltas times
\[
 (A\cdot W_\theta^2)(A\cdot W_\xi^2)/(x_i^2x_j^2x_k^4)
\]
in dual pairings. Its twelve multiplication and twelve derivative rows exhaust the odd space. To fix any light-cone fraction dependence take a top scalar on i, bottom on j and $\theta_k^2\xi_k^2$ graviton internally. Setting the j variables to zero yields $x_j^2$ from the wedges and $x_i^2 x_k^2$ from the deltas, multiplying the traceless tensor $A\otimes A$. The scalar kinetic vertex projects momentum i transversely to the internal line as $\pm A/x_k$, fixing the displayed denominator.

Internal upper delta integration supplies $x_k^4$. The brane lower rows may be replaced by the total external rows modulo saturated cubic rows. On the pole
\[
 A\cdot\Omega_+=x_ix_j(A\cdot W_\theta^2),\qquad
 B\cdot\Omega_-=\pm y_i^2y_j^2(A\cdot W_\xi^2)/(x_ix_j).
\]
The second follows from $2(n_i\cdot B)n_i-t_iB=-y_i^2A$ and the crossed skew products checked in the script. Restoring T gives (3).

For the optional pure pole use
\[
 C_{\rm pure}=\frac zS(\sum_i s_i m_i)\otimes(\sum_j s_j p_j). \tag{4}
\]
On $S=0$ the D3 one-point function saturates four internal variables of the bulk $\delta^{16}$. In the plus sector the remaining broken rows give $P\cdot(\sum\widetilde N_i q_{i+}/x_i)^2$ with $P=\sum n_i$ null, as seen in a frame with just $P_{12}$ nonzero. The minus sector uses y. Modulo Q and the image killed by P the plus row reduces to $\pm\widetilde A H_+/(x_1x_2x_3)$. The wedge vector $2(P\cdot A)A-A^2P$ is unchanged under $A\to A+cP$. Its coefficient along each $n_k$ is therefore $-A_{ij}^2=x_ix_js_k$ using the complementary pair. This gives (4) up to the constant z. Only $z=0$ is needed for uniqueness.

## Conversion poles and polynomial remainder

At $x_i=0$ with nonzero $y_i$ and generic null $n_i$, the regular y frame has $q_{i+}=N_i\xi/\sqrt{y_i}$ of rank two. Two rows disappear linearly in $x_i$. LSWY (2.28–30) supplies the two surviving plus rows and four minus rows involving the open variable. In the complementary two-bulk one-open degree-ten amplitude there are two plus and three minus slots per flavour. Multiplication and derivative constraints leave only one minus slot per flavour. Thus after extracting the total delta, the plus wedge in the residue contains **no** $q_{j+}$. The remaining minus vector is a combination of $n_j,n_k$ with coefficients independent of the direction of $n_i$. The scale of the surviving plus wedge is carried by the rank-two Plücker vector $n_i$ and a factor depending only on $y_i$.

Eliminate $q_k$ using the delta. The $q_{j+}^2$ term in $\Omega_+$ has coefficient $x_i^2$. Since T already contains $x_i$, a double or higher pole of C produces a forbidden residue or a multiple pole. For a simple pole the mixed $q_{i+}q_{j+}$ term requires its first vector along $n_i$, the annihilator of wedges of the surviving plane with arbitrary vectors. The opposite branch transposes this constraint.

After removing (3),(4), multiplication by T clears the allowed poles. Away from T zero, extraction on diagonal spinors needs only linear elimination with nonzero x and y. The three quadrics $n_i^2=x_iy_i$ after tangent conservation form a normal complete intersection with irreducible constant-dimensional fibres over the four tangent coordinates and smooth locus containing all points with every $n_i\ne0$. The omitted set has codimension greater than one. The coordinate divisors are reduced and irreducible. Thus no additional denominators survive. Rotation covariance with three normal vectors gives only the metric and nine outer products with polynomial coefficients by orthogonal invariant theory. They stay independent generically on each coordinate divisor. The allowed row and column poles therefore give
\[
 C_{\rm rem}=F\,1+\sum c_{ij}m_i\otimes p_j,
\]
where the complete relabelling and transpose invariant degree-two, boost-neutral ansatz is
\[
\begin{aligned}
 F&=c\sum t_i+d\sum u_i,\\
 c_{ii}&=e t_i+f(t_j+t_k)+g u_i+h(u_j+u_k),\\
 c_{ij}&=m(t_i+t_j)+n t_k+p(u_i+u_j)+q u_k+r(x_iy_j-x_jy_i).
\end{aligned}
\]
The symmetric tangent bilinears reduce to t's. The last antisymmetric term is essential.

For the first-vector residue contract with $n_i$ but replace $n_i\cdot m_i$ by **$y_i/2$**. Indeed in a frame $n_i=n_0+(t_i/2)v$ with null $n_0,v$ and $n_0\cdot v=1$, the wedge along $n_0$ survives, the transverse part is first order and the v component is second order because both factors leave the plane. Only the variation of $n_i$ contributes to $n_i\cdot\Omega_+/x_i$ at leading order.

## Exact obstruction

Set $x=(0,1,-1)$, $y=(l-j,j,-l)$, $(u_1,u_2,u_3)=(u,v,w)$. Twice the contraction in the p basis is
\[
\begin{aligned}
 L={}&(l-j,w,-v)c_{ij}+2F(l-j)(1,0,0)\\
 &-l(aS+b'l)(1,-1,0)+j(aS+b'j)(1,0,-1)\\
 &+z(l-j)(s_1,s_2,s_3).
\end{aligned}
\]
The apparent pair denominator cancels since $y_i/2-n_i\cdot n_j/x_j=-s_k/(2x_j)$. Require $L_1=\partial_v L_2=\partial_w L_2=0$. At $z=0$ these give rank eleven in thirteen unknowns. The two-parameter solution has $a=2d,b'=2c-4d,f=-2d,m=r=d,n=-d$ and all remaining parameters other than c,d zero.

On $x=y$ the trace equation reads
\[
 6F+\sum c_{ii}+\sum_{\{i,j\}}
 \frac{c_{ij}u_k-t_k(aS+b't_k)}{x_ix_j}+zS=0 .
\]
Here $(m_i-m_j)^2=-s_k/(x_ix_j)$ and (4) has trace $zS$. Clearing $x_1x_2x_3$ raises the rank to thirteen. With z retained one gets $a=-2z,b'=8z$, consistent with the disk shape. With z removed the difference vanishes. [Exact checks](check_three_bulk.py) test the spinor products, pure lift and polynomial ranks. They do not certify the spectrum or locality assumptions.

## Observable

Relative to the local $R^2$ disk term, the order-six disk term is $\alpha'\zeta(3)(4t-S)/(4\zeta(2))$ in string metric momenta, with $t=n_1^2=n_2^2$. The half-difference under normal reversal, divided by $n_1\cdot n_2$ after stripping the common tensor, is therefore $-\alpha'\zeta(3)b/(2\zeta(2))$. [Sen](https://arxiv.org/pdf/2104.11109) (6.28),(7.1) and [the multi-instanton extension](https://arxiv.org/pdf/2104.15110) (11–25) give the leading pure input $b_k=2\pi\sqrt k\,\sigma_{-2}(k)e^{2\pi i k\tau}/(\zeta(3)y^{3/2})$, $y=\mathrm{Im}\,\tau$. The odd coefficient in disk units becomes
\[
 -\frac{\pi\alpha'}{\zeta(2)y^{3/2}}\sqrt k\,\sigma_{-2}(k)e^{2\pi i k\tau}.
\]
This avoids a lower D3 normalisation. [THREE-OPEN](THREE-OPEN.md) gives a second observable. Neither fixes the signed transfer to four photons.
