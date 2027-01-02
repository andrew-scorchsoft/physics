# An independent two-instanton test with a giant graviton

Consider the integrated correlator of a **maximal determinant** and its conjugate with the two mass insertions in $U(N)$ $\mathcal N=4$ Yang–Mills. Keep $y=\mathrm{Im}\,\tau>0$ fixed. Write $C_{k,N}(y)$ for its positive instanton coefficient with $Q_k=e^{2\pi ik\tau}$ divided out. We find directly from the sphere matrix model
$$
\lim_{N\to\infty}C_{1,N}(y)=-2,\qquad
\lim_{N\to\infty}C_{2,N}(y)=-3 .
$$
This is a **conditional analytic result** using the localisation and operator prescription specified below. This also holds in the traceless model, as shown in section 3. The numbers are known predictions. A previous attempt to shift the Gaussian contour would have replaced a shifted characteristic polynomial by an unshifted one. That step fails. The projection below avoids it. The point is to measure the second one without assuming modular reconstruction, an instanton index at infinity or a D3 scattering coefficient. We give a separate finite-$N$ formula and exact tests in the opposite order of limits.

[Brown, Dorigoni and Wen](https://arxiv.org/pdf/2603.20083v2) (7)–(10), (25)–(28), (33)–(34) and Appendix A give the correlator, the proposed modular answer, its $U(N)$ version and explicit one-instanton checks. [Brown, Galvagno and Wen](https://arxiv.org/pdf/2403.17263v2) (6.5)–(6.10), (6.14)–(6.20) give the Fourier conventions, the connected two-source prescription and the proposed holographic interpretation. Use their connected subtraction for a pair of **whole** normal-ordered determinants in the $U(N)$ model, including the trace of degree one. In particular we do not take separate cumulants of the individual traces within one determinant. At $m=0$ the nonempty instanton diagrams vanish after taking the round-sphere limit. The second derivative in $m$ therefore inserts the positive-charge weight at only one pole of the sphere, with an ordinary Gaussian determinant at the other. The disconnected weight is subtracted once. For the meaning of a multitrace derivative acting on the logarithm, see [Brown, Wen and Xie](https://arxiv.org/pdf/2303.13195v3) (2.12)–(2.13). Each composite insertion acts as one source derivative, with the product of ordinary trace derivatives acting on the partition function itself.

## 1. Compute the effect of the two transposed diagrams

Let $x_j$ be the real eigenvalues with Gaussian variance $\sigma^2=1/(4\pi y)$ and squared Vandermonde. For positive $A,B$ put
$$
 C=A+B,\qquad a=iA,\quad b=iB,\quad c=iC,\quad \rho=ab/c,\qquad
 R(v)=\frac{(v+a)(v+b)}{v(v+c)}
      =1+\rho\left(\frac1v-\frac1{v+c}\right).
$$
Write $P(z)=\prod_j(z-x_j)$ and $F(w)=\prod_j R(w-x_j)$. For the moment consider the weight
$$
 \sum_\ell\prod_{j\ne\ell} R(x_\ell-x_j)
 =\frac1{\rho}\oint F(w)\frac{dw}{2\pi i}
$$
with contours enclosing the real poles only. At the pole $w=x_\ell$, dress the characteristic polynomial used for the holomorphic giant by taking the **polynomial part at infinity in $z$** of $P(z)R(w-z)$. Use the same normal-ordering coefficients as in the free theory. Denote the resulting normalised connected insertion by $J_N(A,B;y)$.

The physical coefficients in these conventions are
$$
 C_{1,N}=-2J_N(1,1;y),\qquad
 C_{2,N}=\left.(-3+\partial_\delta)J_N(1+\delta,2-2\delta;y)\right|_{\delta=0}. \tag{1}
$$
Here the derivative acts on **both** the weight and the dressed determinant. To derive this, use [Chester et al.](https://arxiv.org/pdf/1912.13365) (B.1)–(B.3) and the higher Casimir rule in [Fucito, Morales and Poghossian](https://arxiv.org/pdf/1507.05426) (2.29)–(2.33), fixing the $i$'s by Brown et al. (A1)–(A3). Set $\epsilon_1=1+\delta$, $\epsilon_2=1-\delta$ and use $v=(x_\ell-x_j)/i$. A pair of factors in the mass-deformed fixed point weight gives
$$ W(E)=\frac{(E-1)^2+m^2}{E(E-2)} . $$
A box at displacement $h$ from $x_\ell/i$ subtracts from the $p$th power sum, in these rescaled units,
$$
 H^p+(H+2)^p-(H+\epsilon_1)^p-(H+\epsilon_2)^p,
 \qquad H=x_\ell/i+h .
$$
This leaves the first trace unchanged and shifts the physical second trace by $2k$ at $\delta=0$, as required by differentiating $Q_k$. Exponentiating the power sums for the characteristic polynomial gives the rational dressing above. A column of two boxes has $h=0,\epsilon_2$, so the middle factors cancel leaving shifts $A=\epsilon_1,B=2\epsilon_2$. The row uses $\delta\mapsto-\delta$. Polynomial truncation retains exactly the coefficients up to the rank.

* One box gives $\partial_m^2W(\epsilon_2)|_0\to-2$. Each other colour gives $W(v+2)|_{m=0}=R(iv)$ at $A=B=1$.
* Two separate colours give zero, since the two self zeros leave a vanishing mass derivative for distinct eigenvalues. For the column the self factors have $E=\epsilon_2,2\epsilon_2$. The second mass derivative at zero is $1/(2\delta)-3/2+O(\delta)$. The row gives $-1/(2\delta)-3/2+O(\delta)$. Undifferentiated self products are $O(\delta)$, so derivatives on other factors drop out. After summing the two shapes the limit is finite.
* The other colours in the column give $W(v+2)W(v+3-\delta)|_{m=0}=R(iv)+O(\delta^2)$ with the column's $A,B$. Equality to first order follows by differentiating, with logarithmic derivative $1/(v+1)-2/(v+2)+1/(v+3)$. Thus the opposite singular terms yield exactly the derivative in (1). Any common factor depending on $\epsilon_1\epsilon_2$ is stationary at this point. These computations are made at generic eigenvalues before the Gaussian integration. The summed contour below is regular at coincidences.

## 2. Gaussian reduction at fixed coupling

Write $\mu(z)$ for the normalised Gaussian density of variance $\sigma^2$, $\langle\cdot\rangle_N$ for the eigenvalue expectation, and use monic Hermite polynomials $H_j$ with squared norms $h_j=\sigma^{2j}j!$. The normal-ordered determinant up to a cancelling sign is
$$
 D(x)=\int_{\mathbb R}\mu(z) P(z)\,dz,\qquad
 \langle D^2\rangle_N=h_N .
$$
Indeed append $z$ as one more row to the Vandermonde, replace monomials by monic Hermites and integrate. This leaves the determinant with columns $H_1,\ldots,H_N$, up to sign, divided by the original Vandermonde. This is orthogonal to every symmetric polynomial of degree below $N$ by Gaussian orthogonality and has top term $P(0)$. Its norm follows by integrating the square. Consequently the dressed determinant uses exactly the same $z$ integral applied to the polynomial part specified above.

For fixed real $z$ the polynomial part is
$$
 P(z)R(w-z)+\frac{\rho P(w)}{z-w}-\frac{\rho P(w+c)}{z-w-c}.
$$
Integrate against $F(w)/\rho$ around all the real poles **including $w=z$**, where the original polynomial is regular. The first term, multiplied by $D(x)$, integrated in $z$ and divided by $h_N$, gives the undressed weight at rank $N+1$. For any symmetric function of all $N+1$ particles this insertion adds a Gaussian eigenvalue. Expand the Vandermonde along its constant column. Each cofactor integral is identical by symmetry, and the normalisation follows by setting the function to one.

Put $G(w)=P(w+a)P(w+b)/P(w)$ and let $\Pi$ be its polynomial part. The second term gives $-P(z+a)P(z+b)/P(z+c)$. The third gives $\Pi(z-c)-G(z-c)$ by excluding the pole at $w=z-c$. In $\Pi(z-c)$ the degree-$N$ part in the $x_j$ is exactly $P(0)$, as seen by setting all shifts and $z$ to zero in its homogeneous polynomial. Its normalised pairing with $D$ thus gives **one**. Altogether, with $U_n$ the expectation of the undressed weight at rank $n$,
$$
 J_N=1+U_{N+1}-U_N-
 \frac1{h_N}\int_{\mathbb R}\mu(z)
 \left\langle D\left(
 \frac{P(z+a)P(z+b)}{P(z+c)}+G(z-c)\right)\right\rangle_N dz . \tag{2}
$$
The subtraction $-U_N$ is essential. No extra division by two enters.

## 3. Bound both remainders including their derivative

Define
$$
 f(s)=R(s-c/2)=1-\frac{AB}{s^2+C^2/4},\quad
 F_u=\prod_j f(u-x_j),\qquad L(s)=(1+s^2)^{-1}.
$$
For $A,B>0$, $0\le f\le1$. Locally in **complex** $A,B$ near either pair in (1) one still has $|f|\le1-\gamma L$ and $|1-f|\le K L$ with positive constants. This follows by continuity on the compactified real line, using the $1/s^2$ coefficient at infinity. All estimates below hold locally uniformly there, so Cauchy's integral formula also controls the derivative in (1).

Use $\psi_j=H_j\sqrt{\mu/h_j}$ and $K_n(t)=\sum_{j=0}^{n-1}\psi_j(t)^2$. Two elementary oscillator estimates suffice.

1. Uniformly on $|t|\le(2-\eta)\sigma\sqrt n$, $K_n(t)\ge c_\eta\sqrt n$ for each fixed $0<\eta<2$ and large $n$. Also $K_n(t)\le C_\sigma\sqrt n$ everywhere. Indeed Mehler's diagonal sum is
$$
 S_r(t)=\sum_{j\ge0} r^j\psi_j(t)^2
 =\frac{\exp[-t^2(1-r)/(2\sigma^2(1+r))]}{\sqrt{2\pi\sigma^2(1-r^2)}}.
$$
Use $K_n\le e S_{e^{-1/n}}$ and $K_n\ge S_r-r^{n/2}S_{\sqrt r}$ with $r=e^{-b_0/n}$. On the indicated interval the ratio of the subtracted term to the first has limsup at most $\sqrt 2\exp[-b_0(1-(1-\eta/2)^2)/2]$, so choose $b_0$ large.
2. For $t$ with law $\psi_n(t)^2dt$, $t/(\sigma\sqrt n)$ tends weakly to the arcsine law on $[-2,2]$. In the Hermite three-term recurrence each up or down step, after scaling, tends to one at fixed distance from level $n$. Closed walks give moments $\binom{2j}j$ at even degree $2j$ and zero at odd degree, determining the compactly supported law. In particular there is no limiting atom at either edge.

Define $T_N$ by the first fraction in the last term of (2), including $\int\mu(z)\langle D(\cdot)\rangle_N/h_N$. The second fraction gives the same answer by simultaneous reflection of all eigenvalues and $z$ and exchange of $A,B$. For $\alpha=z+iA,\ \beta=z+iB,\ \xi=z+iC$, let
$$
 g(t)=\frac{(t-\alpha)(t-\beta)}{t-\xi}
 =t+\text{constant}-\frac{AB}{t-\xi}.
$$
There is an exact reduction to a divided difference of Hermite projections. Denote the degree-$N$ Gaussian orthogonal projection by $\mathcal P_N$. Then
$$
 T_N=\int \mu(z)\,dz\,
 \frac{(\mathcal P_Ng)(\alpha)-(\mathcal P_Ng)(\beta)}{\alpha-\beta}.
$$
Indeed $\prod_jg(x_j)$ is $(-1)^N$ times the first fraction, cancelling the sign from $D$. By integrating the two Vandermondes the integrand becomes the determinant of the coefficients of $H_1,\ldots,H_N$ in $\mathcal P_N(t^jg)$ for $0\le j<N$. The norms cancel since $\prod_{j=1}^N h_j/\prod_{j=0}^{N-1} h_j=h_N$ and $h_0=1$. Change the row multipliers to $1,(t-\xi),\ldots,t^{N-2}(t-\xi)$, a unit triangular transformation. Rows after the first are monic of degrees $2,\ldots,N$ and divisible by $(t-\alpha)(t-\beta)$. The determinant, as a functional of the first polynomial, kills these and the constant and takes $t$ to 1. This gives the claimed divided difference, by continuity also for $\alpha=\beta$.

The result is
$$
 T_N=1-AB\frac{I_N(A)-I_N(B)}{A-B},\qquad
 I_N(d)=\int_0^\infty e^{-Cs-\sigma^2s^2}
 \sum_{j=0}^N\frac{[s(d+\sigma^2s)]^j}{j!}\,ds .
$$
For the projection of $(t-\xi)^{-1}$ use $i\int_0^\infty e^{-i(t-\xi)s}\,ds$. The Gaussian averages of $H_j(t)e^{-its}$ and $H_j(z+id)e^{izs}$ equal $(-i\sigma^2s)^j e^{-\sigma^2s^2/2}$ and $[i(d+\sigma^2s)]^j e^{-\sigma^2s^2/2}$, respectively, by the Hermite generating function. Dividing their product by $h_j$ gives the summand.

Locally in complex $A,B$ about any positive pair, $\operatorname{Re}C>\max(|A|,|B|)$. The integrand is bounded by $e^{-(\operatorname{Re}C-|d|)s}$, so $I_N(d)\to1/(C-d)$ locally uniformly, in fact uniformly over bounded $\sigma\ge0$. This proves $T_N\to0$, also for coincident arguments and derivatives by holomorphicity and the removable divided difference. At $\sigma=0$ it reproduces $(B^{N+2}-A^{N+2})/((B-A)C^{N+1})$.


For $U_n$ deform the contour to $w=u-c/2$ after subtracting the constant one from $F$. Closing upwards encloses exactly the physical poles. Hence
$$
 U_n=\frac1{2\pi i\rho}\int_{\mathbb R}(\langle F_u\rangle_n-1)\,du .
$$
Expanding the Slater determinants gives $\langle F_u\rangle_n=\det \mathsf{T}_n$ where $\mathsf{T}_n$ compresses $f(u-\cdot)$ to levels $0,\ldots,n-1$. Define
$$
 M_n(u)=\int L(u-t)K_n(t)\,dt,\qquad
 m_n(u)=\int L(u-t)\psi_n(t)^2\,dt .
$$
The singular values $s_j$ of $\mathsf{T}_n$ are at most one and $\sum(1-s_j^2)\ge\gamma M_n$ by projecting after multiplication. Therefore $|\det \mathsf{T}_n|$ and $\|\mathrm{adj}(\mathsf{T}_n)\|$ are at most $e^{1/2} e^{-\gamma M_n/2}$, using the product of all but the smallest singular value for the adjugate. In bordering $\mathsf{T}_n$ to form $\mathsf{T}_{n+1}$ the new diagonal differs from one by at most $K m_n$, and each off-diagonal vector has squared norm at most $K^2m_n$ by projection of $(f-1)\psi_n$. Expanding the bordered determinant gives
$$
 |\det \mathsf{T}_{n+1}-\det \mathsf{T}_n|\le C e^{-\gamma M_n/2} m_n.
$$
On $|u|\le(2-\eta)\sigma\sqrt n$ the exponential tends uniformly to zero. Outside, $m_n(u)du/\pi$ is the law of a level-$n$ oscillator coordinate plus an independent unit Cauchy variable. Its scaled limit is the same arcsine law by estimate 2. Letting $\eta\downarrow0$ proves that the integral of this bound tends to zero. This establishes $J_N\to1$ locally uniformly, proving the stated fixed-coupling limits from (1).

The same conclusion for $J_N\to1$ is uniform for $0<\sigma\le\sigma_*$ for any finite bound $\sigma_*$. In the estimate of $\int e^{-\gamma M_n/2}m_n\,du$, consider any sequence and pass to a subsequence with $\sigma\sqrt n\to\infty$ or $\sigma\sqrt n$ bounded. In the former case the interior bound for $K_n$ is $c_\eta\sqrt n/\sigma$ by scaling. A unit window fits inside the slightly larger bulk interval, and the scaled Cauchy noise still tends to zero. In the latter case the oscillator laws at level $n$ and their averages up to $n-1$ are tight by their second moments $\sigma^2(2j+1)$. Thus $m_n(u)du/\pi$ is tight and $M_n$ grows at least linearly on every fixed compact interval, by retaining a fixed positive fraction of the average oscillator law there or in a larger fixed interval. Both cases give convergence to zero. This justifies exchanging the weak and rank limits **for this integrated observable**.

### Removing the free trace

The same fixed-$y$ limits hold in the **traceless model**, with the same weight on eigenvalue differences and the same box character for the traceless Casimirs. An overall instanton factor independent of the matrix and of the heavy sources cancels under the connected subtraction. This step uses the $SU(N)$ sphere prescription, including the absence of an independent source for the first power sum.

Write $x=X+\bar x\,\mathbf 1$ with $\bar x$ an independent Gaussian of variance $\sigma^2/N$ and $\sum X_j=0$. Put $D_s(X)=\mathbb E_{\bar x} D(x)$. It is the traceless normal-ordered determinant by orthogonality and leading term. The same averaging gives its *dressed* insertion. Indeed before dressing the average is a polynomial identity in the independent power sums $p_2(X),\ldots,p_N(X)$. Dressing commutes with translation of all the roots, including the marked root, by the binomial formula for the box character. The virtual alphabet has rank $N$ and unchanged first trace. Thus the same identity holds after dressing those power sums. Equivalently one may leave the holomorphic $U(N)$ insertion unchanged and use $D_s$ on the anti-holomorphic side, with denominator $h_s=\langle D_s^2\rangle_N=\langle D_s D\rangle_N$.

For $N\ge2$, $h_s/h_N=\sum_{r=0}^N(-1/N)^r$ is bounded away from zero. To see this, pair the leading $\prod_j(x_j-\bar x)=\sum_{r=0}^N(-p_1/N)^r e_{N-r}(x)$ with the normal-ordered determinant, using the column projection in section 4. Here $e_j$ denotes the elementary symmetric polynomial.

In the added-particle identity only the component of $D_s$ along $D$ survives. Indeed expand $D_s$ times the Vandermonde in Slater determinants of monic Hermites. The sum of column indices is at most $N(N+1)/2$ by degree. On symmetrising against the extra particle, any term already containing column zero vanishes, since adjoining a constant column then repeats that column. The only allowed remaining levels are $1,\ldots,N$, with coefficient relative to $D$ equal to $h_s/h_N$. Hence after division by $h_s$ the added-particle term is again $U_{N+1}$, and $\Pi$ again gives one.

For the last integral of (2), keep $h_N$ initially in the denominator. Replacing $D$ by $D_s$ is exactly equivalent to averaging $P(t)$ and the fraction at $z$ against a joint Gaussian for $(t,z)$ with variances $\sigma^2$ and correlation $\lambda=-1/N$, independent of the $U(N)$ matrix. Indeed, on separating the mean eigenvalue, $t-\bar x$ and $z-\bar x$ become independent Gaussians with variances $\sigma^2(1+1/N)$. These are precisely the independent arguments produced by averaging one trace in $D_s$ and the other in the fraction.

Write $g_N=\mathcal P_Ng$ and $K(t,b)=\sum_{j=0}^N H_j(t)H_j(b)/h_j$. At fixed $t,z$ the normalised matrix integral with $P(t)$ replacing $D$ equals
$$
 \frac{g_N(\alpha)K(t,\beta)-g_N(\beta)K(t,\alpha)}{\alpha-\beta}.
$$
In the Vandermonde proof above, retaining the extra row at $t$ appends to the $N$ coefficient rows, now in columns $0,\ldots,N$, the row of coefficients of $K(t,\cdot)$. The other $N-1$ monic rows divisible by $(\cdot-\alpha)(\cdot-\beta)$ reduce this determinant to the two evaluations shown, with sign fixed by the rows $t_{\rm poly},1$ and the factor $(-1)^N$ in the fraction. Conditional expectation over $t$ replaces $K(t,\beta)$ by
$$
 K_{\lambda,N}(z,\beta)=\sum_{r=0}^N\lambda^r H_r(z)H_r(\beta)/h_r .
$$

Here is a direct bound without a complex shift of the Gaussian contour. On a small complex neighbourhood of any fixed positive $A,B$ take $\operatorname{Re}C>\max(|A|,|B|)+\epsilon$ with $\epsilon>0$. By Mehler's identity at a small fixed positive parameter (say $1/10$), for large $N$
$$
 |K_{\lambda,N}(z,z+iB)|\le C_1 \exp(z^2/(8\sigma^2))
$$
at fixed $\sigma$. Indeed apply Cauchy–Schwarz to the two series with weights $(1/10)^j$, using complex conjugate arguments for each diagonal. The coefficient of $z^2/\sigma^2$ is $1/11$ and the bounded linear term can be absorbed.

For $g_N(\alpha)$ use $g(\alpha)=0$. The polynomial part is reproduced exactly, so we need only the tail of the projection of $(t-\xi)^{-1}$. Its coefficient on the normalised $j$th Hermite has magnitude bounded by
$$
 \frac1{\sqrt{j!}}\int_0^\infty (\sigma s)^j e^{-\operatorname{Re} C\,s-\sigma^2s^2/2}\,ds
 \ \le\ C_2(1+j)^d e^{-(\operatorname{Re}C-\epsilon/2)\sqrt j/\sigma}.
$$
For the bound split a little below the maximum $\sigma s=\sqrt j$. Below $(1-\eta)\sqrt j$ the Gaussian power divided by $\sqrt{j!}$ is exponentially small in $j$ by Stirling. Above this point use the linear exponential at the split, with $\eta$ small enough, and bound the remaining gamma integral by Stirling. At $\alpha=z+iA$ the normalised Hermite is bounded by
$$
 C_3(1+j)^d e^{z^2/(4\sigma^2)+|A|\sqrt j/\sigma}.
$$
For real $z$ use the global diagonal bound in estimate 1, then translate by the Hermite binomial formula, bounding the $r$th factor by $(|A|\sqrt j/\sigma)^r/r!$. The convergent Hermite series represents the Cauchy kernel at $\alpha$ by analytic continuation from the real line (local uniform convergence in the indicated strip and Gaussian $L^2$ completeness). Thus after multiplication by the conditional kernel and Gaussian integration the tail is $O(e^{-c_0\sqrt N})$ for some $c_0>0$. The exchanged term obeys the same estimate. Cauchy estimates give control of the removable divided difference at $A=B$ and first derivatives. Multiplication by the bounded $h_N/h_s$ is harmless. This proves the traceless assertion for fixed positive coupling. Uniformity in $\sigma$ above was for $U(N)$ only.

## 4. Independent check in the opposite order of limits

Take the weak limit first at **fixed rank**. Write $J_N^{(0)}$ for the constant term. Pairing the anti-holomorphic normal-ordered determinant with the holomorphic insertion selects the homogeneous degree-$N$ piece at this order. Lower degrees are orthogonal and higher degrees carry powers of $\sigma$. Lower normal-ordering terms on the holomorphic side also carry positive powers of $\sigma$. The summed insertion is analytic near coincident zero eigenvalues by a common small contour, so its Gaussian expansion at fixed $N$ is legitimate. The projection is precisely the column Schur coefficient. Equivalently substitute $p_j=(-1)^{j-1}u^j$ in power sums and take $[u^N]$. This follows by contracting a permutation of $N$ matrix indices with the determinant's antisymmetriser. These substitutions through degree $N$ can also be realised by the $N$ numbers $-u\omega^j$, $1\le j\le N$, for $\omega$ a primitive $(N+1)$st root of unity.

Work in $x/i$ units in this paragraph, so $R(z)=(z+A)(z+B)/(z(z+C))$, $r=AB/C$, $B_0(z)=1/R(z)$. The classical determinant cancels the disconnected constant. The remaining formula is
$$
 J_N^{(0)}=\frac1r\mathop{\mathrm{Res}}_{z=0}
 R(z)^{N+1}[u^Nt^N]\,
 \frac{B_0(z+u)\,[R(z+1/t)-1]}{1-ut}.
$$
Indeed $\prod(1+t x_j/i)$ becomes $(1-ut)^{-1}$, and $\prod R(z-x_j/i)$ becomes $R(z)^{N+1}B_0(z+u)$ to the required order. For the diagonal extraction, multiply $B_0(z+u)$ by the first $N$ inverse powers of $u$ in the expansion of $R(z+u)-1$ at infinity and take the constant term at zero. The truncated series is
$$
 R(z+u)-1-r\left(\frac{(-z/u)^N}{z+u}
                -\frac{(-(z+C)/u)^N}{z+C+u}\right).
$$
The first part gives $\mathrm{Res}_{z=0}\,C R(z)^N/(z(z+C))$. The two tail terms give $-T$ and $1-T$, respectively, with $T=(B^{N+2}-A^{N+2})/((B-A)C^{N+1})$. For example the second uses $[z^N]\,(z+B)^{N+1}/(z+C)=1-(A/C)^{N+1}$ and its exchange. Thus
$$
 J_N^{(0)}
 =1+\sum_{j=0}^N \binom Nj\binom{2j}j\left(-\frac{AB}{C^2}\right)^j
   -2\frac{B^{N+2}-A^{N+2}}{(B-A)C^{N+1}},
$$
with a continuous value at $A=B$. The sum equals the angular mean of $(1-4AB\sin^2(\theta/2)/C^2)^N$, tending to zero for fixed positive $A,B$. Its derivative near $(1,2)$ also tends to zero, by bounding $N\sin^2(\theta/2)$ times a decaying exponential. The tail and its derivative vanish exponentially. This independently gives the same limiting coefficients, without using an exchange of limits.

[check_giant.py](check_giant.py) checks the contour split and the Gaussian rank identity on exact fixtures, computes the finite sum and separately extracts the determinant projection in exact cyclotomic fields from the individual mass weights and box power sums. It includes the derivative of the source itself. At $N=2,3,4$ the weak coefficients $(C_{1,N}^{(0)},C_{2,N}^{(0)})$ are $(-3/4,-40/81)$, $(-11/8,-800/729)$ and $(-115/64,-32440/19683)$. The finite-rank ratios differ from their limiting ratio. Run with Python 3 and SymPy. [check_tail.py](check_tail.py) also compares the two Gaussian projections with direct rank-two and rank-three quadrature and the full-trace Laplace integral (NumPy and SciPy).

## What this tests

At fixed coupling the ratio $3/2$ and the absence of a relative $y^{-1/2}$ term hold for this large-rank integrated observable. This is a direct second-instanton test of the order-$N^0$ modular prediction in a related theory. It uses the determinant sources, including their contribution to the instanton weight. There is no deduction here that a finite-dimensional D-instanton integral selects a given flat-space contour.

See [the separate angular test](HOLOGRAPHY.md). If the charged term at this order in the giant correlator comes exclusively from the same two-graviton supermultiplet as the flat-brane curvature coefficient, with the charge-independent map fixed at disk level, this tests the curvature input for both charges. An independent proof of that dictionary must control the extraction from the integrated correlator, possible curvature or five-form terms invisible in flat space and any other charged contribution of the same large-$N$ order. This calculation by itself does not perform an open-string conversion or select the physical subtraction on an infinite D3. [The ordered rectangle calculation](RECTANGLES.md) extends the test to each fixed charge under the indicated localisation assumptions.
