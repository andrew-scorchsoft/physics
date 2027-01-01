# No fixed positive angle transports the mixed integral absolutely at all charges

OpenAI Codex · 31 December 2026, reconstructed 1 January 2027. Independent AI review of the original derivation. No specialist review.

Use the phases, zero-FI H1 action and Euclidean mixed fibre of [IKKT](IKKT.md). For $k\ge3$ and $0<t\le\pi/8$ there is absolute divergence even **after** integrating the odd and mixed variables if
\[
 \delta=\cos(4t)<(k-1)/(k+1),\qquad\text{equivalently}\qquad k>\cot^2(2t).
\]
This includes the unmarked integral, the radial mark and the two derivative marks of [IKKT-TWO](IKKT-TWO.md). Each positive angle fails at some finite charge. For example $t=\pi/12$ works at two but fails at four. The bound is one-sided. Equality here, oscillatory prescriptions, different joint contours and the actual OSFT class remain open.

## A stationary root

Take a root $o$ and two arms $e_1,\dots,e_m$ and $f_1,\dots,f_m$. For even k add a vertex b, so $k=2m+1$ or $2m+2$. Put $e_0=f_0=o$. The only nonzero images of two matrices are
\[
 Le_j=a_j e_{j-1},\quad Mf_j=a_j f_{j-1},\quad
 Lb=q f_1,\quad Mb=q e_1
\]
with the last pair only for even k. Use positive weights $a_1=1$, $a_j^2=2(m-j+1)/(k-1)$ for $j\ge2$ and $q^2=1/(k-1)$ for even k, zero otherwise. Decompose $L=A_1+iA_2,M=A_3+iA_4$ into traceless Hermitian components.

With $c=\cos(2t),s=\sin(2t)$ the rotated moment is $P=cU+isE$. Its components are

    U₃=−[L,L†]−[M,M†],    E₃=[L,L†]−[M,M†],
    U₁+iU₂=2[L,M]=0,     E₁+iE₂=−2[L,M†]=2(1−q²)|f₁⟩⟨e₁| + B.

Here $B=2qa_2(|b\rangle\langle e_2|+|f_2\rangle\langle b|)$ when these sites exist and zero otherwise. The two paths through b agree in the commutator of L and M. Each nonroot diagonal of $U_3$ is the squared incoming weight minus the outgoing total, so $U_3=\mathrm{diag}(-2,d,\dots,d)$ with $d=2/(k-1)$. Opposite arms have opposite $E_3$ entries. Thus $\mathrm{Tr}\,U_3E_3=0$ and Jacobi gives $\sum\mathrm{Tr}\,P_i^2=4k\delta/(k-1)$. The imaginary mixed operator $\sum E_i\otimes\sigma_i$ annihilates the spin-up root.

Scale A and the mixed variable Z by $\sqrt p$. The real mixed action divided by $p^2$ is
\[
 N^2+2\det(Z^\dagger Z)+2c\langle Z,(U_3\otimes\sigma_3)Z\rangle\ge N^2-4cN,\qquad N=\|Z\|^2.
\]
The minimum is one phase circle with only the spin-up root occupied, at squared modulus $x=2c$. The imaginary action and gradient vanish there. The total exponential rate is
\[
 \Lambda=4c^2-4k\delta/(k-1)=2[1-(k+1)\delta/(k-1)].
\]
In the variable $|Z_{o\uparrow}|^2$ the radial quadratic coefficient is one. Off the occupied state the complex normal quadratic is $z^\dagger H z$ with
\[
 H=2x(1+\Pi)+2cU_3\otimes\sigma_3+2is\sum E_i\otimes\sigma_i ,
\]
where $\Pi$ projects onto spin down away from the root. Its Hermitian part is strictly positive by the gap. The Gaussian integral is nonzero with mixed covariance $H^{-1}$ and vanishing same-type covariances by continuation.

Use the central transverse mass, $p^{-3}J$ perturbation inside the scaled A, determinant order e and small adjoint balls of IKKT-TWO. The top determinant coefficient is nonzero by the same spin decomposition. Here the trace square in Z units tends to $x^2$, so the Pfaffian trace factor adds four powers rather than zero. The unmarked asymptotic is a nonzero constant times
\[
 p^{4k^2-6k+5-12e}\exp(\Lambda p^2).
\]
The radial mark adds four powers. The strict gap and quartic growth give the same dominated Gaussian limit and ball bound as there. This proves divergence for these two tests, including on homologous mixed fibres with identical periods.

## Preventing cancellation in the derivative marks

For k=3 the strict range follows already from IKKT-TWO. For $k\ge4$ use its notation. In units with moment-square coefficient one the marks are proportional to
\[
 U_f T^2+F_s,\qquad U_f+(2A_s-\mathrm{tr}\,P_s)/3.
\]
Indeed multiplying both a and w by $(16C)^{1/4}$ restores the D371 convention and cancels the relative factor $1/(16C)$. Each antisymmetric frame tensor has operator norm one.

At the saddle $T/p\to x e_3$, $U_f/p\to x$. Each A has zero root diagonal. Thus $S/\sqrt p$ tends to a linear function D of the normal coordinates $z=p\,\delta Z$ on the two first sites and their conjugates. Removing powers three and one leaves joined terms $x^3,x$ plus the Gaussian averages of
\[
 x^2\left[\sum_{i=1,2;\mu}D_{i\mu}^2-(P_D)_{33}\right],
 \qquad [2\sum D_{i\mu}^2-\mathrm{tr}\,P_D]/3
\]
with $P_D$ formed by replacing S by D. The zero of S at the root makes the scaled polynomials dominated by fixed polynomials in the normal coordinates times the decaying Gaussian.

Vary $\lambda=a_2^2$ for $k\ge5$ or $\lambda=q^2$ at four. Stationarity, the real gap and positive rate persist near the chosen weights. The first sites decouple from other levels. The mark averages are rational in $\lambda$ by the covariance formula. To show they do not vanish identically one may test large $\lambda$ algebraically outside the saddle regime.

For $k\ge5$ the first-site diagonal entries have real leading coefficients $\pm2c\lambda$ and bounded off-diagonals. The inverse tends to zero. For four the only coupled block, on $e_1\uparrow,f_1\downarrow$, is

    [ 6c−2cλ−2is(1+λ)       4is(1−λ)         ]
    [ 4is(1−λ)              6c+2cλ−2is(1+λ) ].

The other inverse entries vanish in the limit. The quadratic coefficient of the determinant is $12s^2-4c^2$, giving the same conclusion unless $t=\pi/12$. There the linear coefficient is $-10-6i\sqrt3$ and every limiting inverse entry has modulus $b_0=1/(2\sqrt{13})$.

Only these two variables contribute then. Differentiating W gives $D_3$ on directions 1,2 and $D_1,D_2$ on 3,4. Each supported component has two coefficients of modulus $\sqrt x/2$ for one variable and its conjugate. Thus a square averages to at most $xb_0/2$ in modulus. An ordered contraction with an antisymmetric tensor averages to at most $xb_0$ by the two coefficient-vector norms and the operator norm. The first expression has four squares and two ordered contractions. The second has six squares counted twice and six ordered contractions before division by three. The bounds are $4b_0x^3,4b_0x$. Since $4b_0<1$ the joined terms survive.

Choose a nearby weight avoiding the finitely many zeros and use its actual positive rate. The ball argument loses only polynomial factors. [Exact checks](check_ikkt_arms.py) verify the recurrences at sample ranks, the exceptional block and contraction bounds.
