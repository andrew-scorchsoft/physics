# Direct fixed-charge instanton asymptotics of the maximal-giant integrated correlator

Andrew Lee Ward (research direction). Mathematical derivation and first draft by OpenAI agents; adversarial review, finite-rank comparison and this revision by Claude.

**Working manuscript, revised 2 January 2027. No specialist has reviewed the result.** What was checked, and how, is in the [review report](../precursor-review-20270102/REPORT.md).

## Abstract

The regularised weight-one Eisenstein series in the known modular description of the maximal-giant integrated correlator predicts an order-$N^0$ contribution $-2\sigma_{-1}(k)e^{2\pi i k\tau}$ at every nonzero fixed instanton charge $k>0$. We derive this coefficient directly within the prescribed round-sphere localisation formula, without assuming modular reconstruction or a flat D3-brane scattering dictionary. Three steps circumvent the increasing degree of the determinant insertion. A proper equivariant pushforward controls coincident Coulomb and round equivariant limits of the summed fixed-point expression; an off-round mass derivative reduces the instanton sum to single-colour rectangles, including the derivative of the heavy-operator insertion; and a Gaussian Hermite projection reduces each rectangle to one extra eigenvalue and two Cauchy-projection remainders. The remainders vanish at large rank and fixed positive $\mathrm{Im}\tau$, locally uniformly in rectangle shifts. A separate argument removes the decoupled trace, and exact finite-rank and opposite weak-coupling-order tests check the normalisation. At finite rank the same expressions agree numerically, at several charges, with the published spectral formula once an overall factor $-2$ missing from its printed form is restored. Above charge one the instanton character of the higher sources is an input from the instanton-counting literature, not from the papers that define the correlator. The result directly tests the known modular prediction for arbitrary fixed charge, not the complete finite-rank formula or the transfer from an integrated boundary observable to a flat D3 amplitude.

## 1. Introduction and scope

Integrated four-point correlators of two dimension-two operators in the stress-tensor multiplet and a maximal determinant/conjugate pair provide a nonperturbative probe of giant-graviton dynamics. Brown, Galvagno and Wen [1] obtained an integrated correlator $C_D(\tau;N)$ from supersymmetric localisation, proposed its fixed-complex-coupling large-rank modular completion, and compared the one-instanton sector numerically, computing ranks up to 21 and extrapolating. Brown, Dorigoni and Wen [2] subsequently constructed the much broader spectral/lattice-sum expression. Their PDF eqs. (25)–(27), with the Fourier convention in PDF eq. (11) (HTML eqs. (26)–(28) and (12), respectively), give

```math
C_D(\tau;N)=\widetilde C(N)-\widehat E(1;\tau)
       +O(N^{-1/2})
```

in the large-rank expansion, with coupling-independent $\widetilde C(N)$. For positive Fourier index $k$, the contribution of $-\widehat E(1;\tau)$ is $-2\sigma_{-1}(k)Q_k$, where $Q_k=e^{2\pi ik\tau}$ and $\sigma_{-1}(k)=\sum_{d\mid k}1/d$. The exponential $e^{-2\pi |k|y}$ follows directly by evaluating the Bessel function $K_{1/2}$ in [2], PDF eq. (11) (HTML eq. (12)); it is explicit in [1], PDF eqs. (6.5)–(6.6) (HTML (6.7)–(6.8)). The printed regularised series in [2], PDF eq. (27) (HTML eq. (28)), drops that exponential in its displayed nonzero-mode sum; we use the Fourier expansion with damping. The result is **already predicted** by [1,2]. The main text of [2] reports perturbative checks through 12 loops and one-instanton checks for $N\le10$; its Appendix A gives the one-instanton weight and explains how their spectral representation determines the remaining instanton sectors.

There is a different, independently useful question: can one extract the leading coefficient of each fixed nonzero charge from the original higher-source localisation formula, before requiring any modular ansatz? In particular, the source differentiation acts on the fixed-point weight as well as the classical Gaussian factor. It is insufficient to multiply the latter by an unchanged determinant.

We show that the answer is yes within that specified localisation prescription. It helps to say at once where the arithmetic function comes from. Without the heavy operators, the second mass derivative of the instanton partition function is already known to come only from rectangular Young diagrams and their partial transpositions ([3], Theorem B.1). A formula for each rectangle, found from examples, proved there for $1\times k$ and checked through $k=20$, gives its large-rank expansion at every charge ([3], (3.48)–(3.60)). With the heavy operators, each rectangle is multiplied by a connected, dressed insertion $J_N$, defined in section 3. If $J_N$ were exactly one, $-2\sigma_{-1}(k)$ would follow by an elementary sum over rectangles. The content of this paper is that, at large rank, $J_N$ tends to one and its first derivatives tend to zero. The proof supplies an exact all-fixed-charge reduction and a controlled large-rank limit. It uses no sum over unbounded charges and no assumption of a physical unregulated flat-space D-instanton measure. Neither the G49 instanton period nor a protected curvature coefficient is used.

### Main result

Write $\tau=\tau_1+iy$, $y>0$, and let $C_{k,N}(y)$ denote the coefficient of $Q_k$ from the positive instanton pole in the connected, normal-ordered maximal-determinant integrated four-point observable of [1,2] at fixed integer $k>0$. The ordinary round sphere has unit radius. We use the higher-source fixed-point character of [4] and the mass convention of [3], specified below. References [1,2] print the source-dependent weight only at $k=1$, where it agrees with (2.2)–(2.3); [2] refers to the instanton-counting literature for larger $k$. At $k\ge2$ the character of [4] is therefore part of our definition. Section 7.2 tests it against the spectral formula of [2] at finite rank. In $U(N)$ the first trace source is retained; in $SU(N)$ only traceless composite sources are used. Source normal-ordering coefficients are those at zero mass. Under these definitions, our result is

```math
\boxed{\displaystyle\lim_{N\to\infty} C_{k,N}(y)
        =-2\sigma_{-1}(k)\quad (k>0,\ y>0\ {\rm fixed}).} \tag{1.1}
```

The negative-charge result is its conjugate. In particular the charged coefficients at $k=1,2,3,4$ are $-2,-3,-8/3,-7/2$, respectively. The ratio at charge two relative to charge one is $3/2$. Equation (1.1) is a statement about the **sphere integrated observable**; it is not a determination of a flat four-photon coefficient.

The proof rests on supersymmetric localisation and the specified determinant-source dictionary. The ensuing algebraic and analytic statements concern concrete finite-dimensional Gaussian and fixed-point expressions. No step assumes modularity to determine the positive-charge weight.

## 2. The observable and its fixed-point insertion

On the round sphere let $x_i$ be real Coulomb eigenvalues. At $m=0$ after the round limit, the measure is Gaussian with squared Vandermonde,

```math
d\mathbb P_N(x)=Z_N^{-1}\prod_i d\mu(x_i)\,\Delta(x)^2,\qquad
 d\mu(t)=\frac{e^{-t^2/(2\sigma^2)}}{\sqrt{2\pi\sigma^2}}dt,
 \quad \sigma^2=(4\pi y)^{-1}. \tag{2.1}
```

The $SU(N)$ version constrains $\sum_i x_i=0$. With $Z(\tau,\tau';m)$ the sphere partition function deformed by composite-operator sources $\tau'$, and $\partial_D,\partial_{\bar D}$ the source derivatives that insert the normal-ordered determinant and its conjugate at the two poles, the observable is ([1], PDF (6.14) at one instanton)

```math
C_D=\left.\left[\frac{\partial_D\partial_{\bar D}\partial_m^2Z}{\partial_D\partial_{\bar D}Z}
      -\frac{\partial_m^2Z}{Z}\right]\right|_{m=0,\ \tau'=0}.
```

The observable involves the two mass derivatives and one derivative for each **whole** normal-ordered determinant [1,2,5]. It is not the cumulant of all traces making up a single determinant. At positive charge the $m^2$ insertion at one pole is paired with the ordinary conjugate Gaussian determinant at the other. The disconnected weight is subtracted once. This follows from the vanishing of the **summed** nonempty round-sphere instanton sector at $m=0$ (including each finite polynomial source coefficient; see the regularity and corner-zero argument in section 3) and the connected two-composite-source prescription. Individual fixed-point summands can be singular at the round parameters, so this vanishing is not asserted diagram by diagram. Mixed nonempty instanton/anti-instanton sectors enter only at higher mass order. A source-independent, matrix-independent instanton factor cancels after connected subtraction. The usual decoupled holomorphic factor is likewise irrelevant in the mixed-source observable: if part of the holomorphic source differentiations hits such a factor, the remaining matrix insertion has lower polynomial degree and vanishes upon pairing with the orthogonal conjugate determinant. This is not permission to add a source-dependent contact term that changes the specified observable.

Introduce temporarily $\epsilon_1=e=1+\delta$, $\epsilon_2=f=1-\delta$, and $u=m^2$ in the fixed-point weight. Plane parameters are **auxiliary computation variables**, not a definition of the physical giant observable on a squashed sphere. Use the paired tangent factor

```math
W(E;u)=\frac{(E-1)^2+u}{E(E-2)}. \tag{2.2}
```

This is the mass convention of [3], eqs. (B.1)–(B.2), and [2, Appendix A] after $\epsilon_1+\epsilon_2=2$. For a one-box self-weight $E=f$ at the round point, $2\partial_uW=-2$; the other colours give the rational factor of [1], PDF eq. (6.13) (HTML (6.15)), and [2], PDF eq. (A3) (HTML eq. (38)). If $h$ is the displacement of a box of colour $\ell$, the universal-character formula shifts the $j$th power sum, in $x/i$ variables, by subtracting

```math
H^j+(H+2)^j-(H+e)^j-(H+f)^j, \qquad H=x_\ell/i+h. \tag{2.3}
```

Return each power sum to the physical $x$ variables by multiplication by $i^j$. This leaves the rank and first trace unchanged, and the second trace shifts by $2k$ at $\delta=0$. Thus the $\tau$ derivative has the same instanton charge as the $Q_k$ convention. Applying the usual generating identity
$\det(1+tX)=\exp[\sum_{j\ge1}(-1)^{j-1}t^j p_j(X)/j]$ packages every higher source into a characteristic polynomial, truncated to degree $N$.

It is important that the off-round character (2.3) changes with $\delta$ as well as the fixed-point weight. In particular a conjugate pair of singular rectangle weights will differentiate the inserted determinant.

## 3. Regularity and the rectangular reduction

### 3.1 The off-round path is valid for the summed inserted sector

We require

```math
2\partial_u Z_{k,N}(0,0;x)=
     \lim_{\delta\to0}2\partial_u Z_{k,N}(-\delta^2,\delta;x), \tag{3.1}
```

where $Z_{k,N}(u,\delta;x)$ is the fixed-charge **summed** Nekrasov contribution with the finite polynomial insertion (or no heavy insertion). Equation (3.1) includes coincident real eigenvalues and subsequently the Gaussian integration. It would not be legitimate term by term.

Here is an equivariant-geometric justification. Let $M(N,k)$ be the smooth framed instanton ADHM space with the standard nonzero stability parameter and $M_0$ its affine quotient. The projective map $M\to M_0$, finite set of torus fixed points and tangent weights are as in [6, section 2]. The tangent pairs are $(E,2-E)$; twisting by $-1-im$ gives the numerator since
$(E-1-im)(1-E-im)=-((E-1)^2+m^2)$.
The higher-source insertion is a product of graded Chern-character components of the virtual class

```math
W^*-(1-t_1)(1-t_2)V^*,
```

with framing and tautological bundles $W,V$. Indeed the box characters of $V^*$ give (2.3) by the finite difference in the two plane directions. Fixing rank, charge and the finite-degree Gaussian normal-ordering coefficients therefore supplies honest polynomial equivariant classes. Denote the insertion times the twisted Euler class by $L$.

Embed $M_0$ in a finite-dimensional torus representation $D_0$ using finitely many nonconstant, homogeneous, torus-eigenfunction generators of its coordinate ring. The dilation
$(B_1,B_2,I,J)\mapsto (tB_1,tB_2,I,t^2J)$
on the quotient is gauge equivalent to simultaneous positive scaling; the generators are traces of nonempty words in $B_1,B_2$ and matrix elements $J(\text{word})I$, so up to an overall sign each generating weight is $n_1e+n_2f+i\sum_j b_jx_j$ with integers $n_1,n_2\ge0$ and $n_1+n_2>0$. The composite $\pi:M\to D_0$ is proper and sends the isolated fixed points to zero. Localisation on $M$ [7, Theorem 2], followed by proper pushforward to $D_0$ and restriction to its only fixed point, gives

```math
\sum_Y\frac{L|_Y}{e_T(T_YM)}
      =\frac{(\pi_*L)|_0}{e_T(D_0)}. \tag{3.2}
```

One does not need compactness of $M$ to apply proper pushforward. The numerator on the right is polynomial in the equivariant variables. The finitely many denominator weights have strictly positive real parts for real $x_j$ and sufficiently small complex $\delta$, uniformly in $x_j$. Thus the summed expression is regular and of at most polynomial growth in real $x_j$ at fixed rank and charge. It is polynomial in $u$ because the tangent pairs remove the odd mass terms. This proves (3.1), also after the Gaussian integration, with the connected subtraction and determinant insertion. It does not assert regularity of each separate partition.

### 3.2 The single-rectangle residue

Now set $u=-\delta^2$ with generic $e/f$. Every removable corner gives a zero $W(f;-\delta^2)=0$. A single $u$ derivative can survive only if the collection of coloured partitions has exactly one removable corner. Therefore there is one nonempty colour, and its diagram is a rectangle of width $p$ and height $q$ with $pq=k$.

For self-box arm and leg indices $0\le h<p$, $0\le v<q$, set $X_{hv}=vf-he$. At this mass the box factor is

```math
\frac{X_{hv}X_{h+1,v+1}}{X_{h+1,v}X_{h,v+1}}.
```

Differentiating the corner replaces its $X_{00}X_{11}$ numerator by one. All other contributions vanish because of the corner zero. The product telescopes: its differentiated value, including the factor two in the mass derivative, is

```math
\frac{2(B-A)}{AB(e-f)},\qquad A=pe,\quad B=qf. \tag{3.3}
```

For another empty colour, the same telescoping in the relative eigenvalue $s=(x_\ell-x_j)/i$ gives $(s+A)(s+B)/(s(s+A+B))$. Telescoping (2.3) gives the corresponding shift of the heavy insertion.

In physical $x$ variables write

```math
a=iA,\ b=iB,\ c=i(A+B),\ \rho=ab/c,\quad
 R(v)=\frac{(v+a)(v+b)}{v(v+c)}
     =1+\rho\!\left(\frac{1}{v}-\frac{1}{v+c}\right), \quad
 P(z)=\prod_{j=1}^N(z-x_j). \tag{3.4}
```

At a selected colour $\ell$ the weight is
$\prod_{j\ne\ell}R(x_\ell-x_j)$, and the characteristic polynomial of the heavy holomorphic insertion is the polynomial part at infinity of $P(z)R(x_\ell-z)$. This is not a contour shift of the unmodified determinant. Normal-ordering coefficients remain those of the free Gaussian model.

Let $D_\ell$ be the holomorphic normal-ordered determinant evaluated using the dressed character, with the same normal-ordering coefficients as $D$. Define $w_\ell=\prod_{j\ne\ell}R(x_\ell-x_j)$ and, for $U(N)$, explicitly

```math
J_N(A,B;y)=\frac{\langle D(x)\sum_\ell w_\ell D_\ell(x)\rangle_N}{\langle D(x)^2\rangle_N}-\left\langle\sum_\ell w_\ell\right\rangle_N.
```

The traceless prescription uses its own determinant and Gaussian measure, treated in section 6. The connected sum, interpreted through its regular continuation at coincident eigenvalues, is symmetric in $A,B$. Equations (3.1)–(3.4) yield

```math
C_{k,N}(y)
  =\lim_{\delta\to0}\sum_{pq=k}
     \frac{2(qf-pe)}{pqef(e-f)}J_N(pe,qf;y), \tag{3.5}
```

an **ordered** rectangle sum. Pairing $(p,q)$ with $(q,p)$ gives a finite expression for each unordered nonsquare:

```math
-\frac{2(p+q)}{pq}J_N(p,q;y)
 +\frac{2(q-p)}{pq}(p\partial_A-q\partial_B)J_N(p,q;y),
 \qquad p<q. \tag{3.6}
```

A square contributes $-2J_N(p,p;y)/p$. In particular

```math
C_{1,N}=-2J_N(1,1;y),\quad
 C_{2,N}=\left.(-3+\partial_\delta)
        J_N(1+\delta,2-2\delta;y)\right|_{\delta=0}. \tag{3.7}
```

The derivative in (3.6) acts on the source itself, not only on the rational weight.

## 4. Gaussian projection: the finite-rank identity

We prove the decisive limit

```math
J_N(A,B;y)\longrightarrow 1 \tag{4.1}
```

locally uniformly in complex $A,B$ near any fixed positive pair, for fixed $y>0$. This also controls the derivatives in (3.6). This section is independent of modular and string considerations.

Let $H_j$ be the monic Hermite polynomial orthogonal for $\mu$, with $h_j=\sigma^{2j}j!$ its squared norm. Up to an irrelevant common sign, the Gaussian normal-ordered determinant is

```math
D(x)=\int d\mu(z)P(z),\qquad \langle D^2\rangle_N=h_N. \tag{4.2}
```

To verify, append $z$ to the Vandermonde, replace monomials by the monic orthogonal basis and integrate the appended row. This leaves exactly columns $H_1,\dots,H_N$, divided by the original Vandermonde. Orthogonality to all lower-degree symmetric polynomials follows from Slater-determinant orthogonality; its leading term is $P(0)$. The norm follows by integrating the squared determinant.

Put $F(w)=\prod_j R(w-x_j)$. The weight sum is the sum of residues of $F(w)/\rho$ at the real poles. Write $U_N$ for its Gaussian expectation. The characteristic polynomial in the same contour, after taking the polynomial part in $z$, is

```math
P(z)R(w-z)
 +\frac{\rho P(w)}{z-w}
 -\frac{\rho P(w+c)}{z-w-c}. \tag{4.3}
```

At fixed real $z$, integrate around the real poles and include $w=z$, at which the full expression (4.3) is regular. The first term adds one eigenvalue to the Gaussian measure. More precisely, for a symmetric function of all $N+1$ particles the normalised pairing with $D$ supplies exactly the $N+1$-particle expectation: expanding the Vandermonde along the constant column gives equal cofactor integrals by symmetry and the integral with function one fixes the normalisation. The second term in (4.3) gives the negative of $P(z+a)P(z+b)/P(z+c)$. Define $G(w)=P(w+a)P(w+b)/P(w)$ and let $\Pi$ be its polynomial part. The third gives $\Pi(z-c)-G(z-c)$, as the pole at $w=z-c$ is not enclosed. The degree-$N$ component of $\Pi(z-c)$ as a polynomial in the eigenvalues is $P(0)$ (set $z$ and the shifts to zero in the homogeneous polynomial); by Gaussian orthogonality its normalised pairing is one.

Subtract the disconnected term $U_N$ once. This yields the exact finite-rank relation

```math
J_N=1+U_{N+1}-U_N-
 \frac1{h_N}\int_{\mathbb R} d\mu(z)\,
 \left\langle D(x)\left[
  \frac{P(z+a)P(z+b)}{P(z+c)}+G(z-c)\right]\right\rangle_N. \tag{4.4}
```

Reflection of the integration variables and interchange of $A,B$ identify the two fractions after integration. Denote the value of the first by $T_N$. Thus $J_N=1+(U_{N+1}-U_N)-2T_N$. The separate terms are essential: the extra eigenvalue does not by itself prove (4.1).

## 5. The two remainders at large rank

### 5.1 The Cauchy-projection term

For fixed $z$ set $\alpha=z+iA$, $\beta=z+iB$, $\xi=z+iC$ with $C=A+B$, and

```math
g(t)=\frac{(t-\alpha)(t-\beta)}{t-\xi}
        = t+\text{constant}-\frac{AB}{t-\xi}.
```

Let $\mathcal P_N$ denote the Gaussian orthogonal projection onto polynomials of degree at most $N$. The Slater-determinant expression for (4.2), paired with $\prod_j g(x_j)$ (the two factors $(-1)^N$, from $D$ and from $P(\alpha)P(\beta)/P(\xi)=(-1)^N\prod_jg(x_j)$, cancel), gives

```math
T_N=\int d\mu(z)\,
       \frac{(\mathcal P_Ng)(\alpha)-(\mathcal P_Ng)(\beta)}
            {\alpha-\beta}. \tag{5.1}
```

For completeness, integrating the two Vandermonde determinants first gives the determinant of the coefficients on $H_1,\dots,H_N$ of $\mathcal P_N(t^j g)$ for $0\le j<N$. Norms cancel because $\prod_{j=1}^Nh_j/\prod_{j=0}^{N-1}h_j=h_N$. Apply a unit triangular row operation replacing the multipliers by
$1,(t-\xi),\dots,t^{N-2}(t-\xi)$.
Rows after the first are monic, of degrees 2 through $N$, and divisible by $(t-\alpha)(t-\beta)$. The determinant as a linear functional of the first row annihilates these polynomials and constants and takes $t$ to one; it is precisely the divided difference in (5.1). This remains true by continuity for $\alpha=\beta$.

Use the Laplace representation

```math
(t-\xi)^{-1}=i\int_0^\infty e^{-i(t-\xi)s}ds.
```

The Hermite generating identity gives

```math
\int H_j(t)e^{-its}d\mu(t)
   =(-i\sigma^2 s)^j e^{-\sigma^2s^2/2},
\qquad
 \int H_j(z+id)e^{izs}d\mu(z)
   =[i(d+\sigma^2s)]^j e^{-\sigma^2s^2/2}.
```

Substitution into (5.1) gives the exact formula

```math
T_N=1-AB\frac{I_N(A)-I_N(B)}{A-B},\quad
 I_N(d)=\int_0^\infty e^{-Cs-\sigma^2s^2}
       \sum_{j=0}^N \frac{\{s(d+\sigma^2s)\}^j}{j!}\,ds. \tag{5.2}
```

Choose a small complex neighbourhood of each positive pair so that
$\mathrm{Re}C-\max(|A|,|B|)>\eta>0$.
The integrand is dominated by $e^{-\eta s}$; the infinite sum gives $I_\infty(d)=1/(C-d)$. Hence $I_N\to I_\infty$ locally uniformly, and the removable divided difference implies $T_N\to0$ even when $A=B$. Holomorphicity controls first derivatives as well. This does not require shifting a Gaussian eigenvalue contour.

### 5.2 The increment of the rank

Set

```math
\varphi(s)=R(s-c/2)=1-\frac{AB}{s^2+C^2/4},\qquad
 \mathcal L(s)=(1+s^2)^{-1},\qquad
 \psi_j(t)=H_j(t)\sqrt{\mu(t)/h_j}.
```

Here $\mu(t)$ denotes the density. For positive $A,B$ we have $0\le\varphi\le1$. On a sufficiently small complex neighbourhood one has $|\varphi|\le1-\gamma\mathcal L$ and $|1-\varphi|\le K\mathcal L$ with constants $\gamma,K>0$, by compactness on the real line with its point at infinity, including the $s^{-2}$ coefficient. After subtracting the constant 1 from $F(w)$, deform the contour for $U_n$ to $w=u-c/2$, closing upwards to pick only the real Coulomb poles. Then

```math
U_n=\frac1{2\pi i\rho}\int_{\mathbb R}
       \left(\det \mathsf T_n(u)-1\right)du,
 \quad
 \mathsf T_n(u)_{ij}=\langle\psi_i,\varphi(u-\cdot)\psi_j\rangle,
 \quad 0\le i,j<n. \tag{5.3}
```

This compression determinant follows by expanding the two Slater determinants in the Gaussian expectation.

Write $K_n(t)=\sum_{j<n}\psi_j(t)^2$,

```math
M_n(u)=\int_{\mathbb R} \mathcal L(u-t)K_n(t)\,dt,\qquad
 m_n(u)=\int_{\mathbb R} \mathcal L(u-t)\psi_n(t)^2\,dt .
```

The singular values of $\mathsf T_n$ are at most one and their squared loss sums to at least $\gamma M_n$: projection can only reduce norms, and multiplication by $\varphi$ has a pointwise contraction; explicitly $\mathsf T_n^{\ast}\mathsf T_n\le \mathsf P|\varphi|^2\mathsf P$, with $\mathsf P$ the projection onto the first $n$ functions, so $\mathrm{Tr}(1-\mathsf T_n^{\ast}\mathsf T_n)\ge\int(1-|\varphi|^2)K_n\ge\gamma M_n$, with no normality assumption. Thus both $|\det\mathsf T_n|$ and $\lVert\mathrm{adj}\mathsf T_n\rVert$ are at most $e^{1/2}e^{-\gamma M_n/2}$ (for the adjugate drop one singular value and use the same product bound). In the bordering step to rank $n+1$, the diagonal increment differs from one by at most $Km_n$ and the squared norm of each off-diagonal block is at most $K^2m_n$. The bordered determinant identity gives

```math
|\det\mathsf T_{n+1}(u)-\det\mathsf T_n(u)|
    \le C_0 e^{-\gamma M_n(u)/2}\,m_n(u). \tag{5.4}
```

Two Gaussian oscillator estimates establish integrable convergence in (5.4).

* In the bulk interval $|t|\le(2-\eta)\sigma\sqrt n$ with $\eta>0$ fixed, $K_n(t)\ge c_\eta\sqrt n$ for large $n$, and everywhere $K_n(t)\le C_\sigma\sqrt n$. Indeed the diagonal Mehler sum is

```math
S_r(t)=\sum_{j\ge0}r^j\psi_j(t)^2
 =\frac{\exp[-t^2(1-r)/(2\sigma^2(1+r))]}
        {\sqrt{2\pi\sigma^2(1-r^2)}}.
```

For the upper bound take $K_n\le eS_{e^{-1/n}}$. For the lower bound take
$K_n\ge S_r-r^{n/2}S_{\sqrt r}$ with $r=e^{-b_0/n}$. On the bulk interval the ratio of the subtracted term to the first is eventually strictly below one by choosing the fixed $b_0$ sufficiently large.
* The probability distribution $\psi_n(t)^2dt$ rescaled by $t/(\sigma\sqrt n)$ converges weakly to the arcsine distribution on $[-2,2]$. The Hermite recurrence becomes a unit up/down transition at fixed distance from level $n$; closed walks give limiting even moments $\binom{2j}{j}$ and zero odd moments, uniquely determining this law. There is no limiting atom at either edge.

On a slightly smaller bulk interval the convolution $M_n(u)$ grows uniformly at least as $\sqrt n$, by retaining a fixed unit window. On its complement the probability law $m_n(u)du/\pi$ is the oscillator law plus independent standard Cauchy noise; after division by $\sigma\sqrt n$ its weak limit is still arcsine. The integral of the right side of (5.4) therefore tends to zero by the bulk bound and then by sending $\eta$ to zero. Its bound holds locally uniformly for complex shifts. Combined with (5.3), this proves $U_{N+1}-U_N\to0$. Together with section 5.1, (4.4) proves (4.1).

Because the sums in (3.5)–(3.6) are finite for fixed charge, there is no need for estimates uniform in $p,q$ or $k$. The first derivative terms vanish by Cauchy's formula. Summing the remaining contributions gives $-2\sum_{p\mid k}1/p$, proving (1.1) for the $U(N)$ prescription.

## 6. Removing the free trace

The $SU(N)$ sphere prescription requires a separate argument; universality of the coupling-dependent spectrum is not assumed. Decompose $x=X+\bar x\mathbf 1$, where $\sum_jX_j=0$ and the trace coordinate $\bar x$ is a Gaussian independent of $X$ of variance $\sigma^2/N$. The averaged insertion

```math
D_s(X)=\mathbb E_{\bar x} D(X+\bar x\mathbf 1)
```

is the traceless Gaussian normal-ordered determinant, by orthogonality and its top-degree term. This averaging commutes with the higher-character dressing: it is a polynomial identity in $p_2(X),\dots,p_N(X)$, and simultaneous translations commute with box-character binomial expansion, including the marked root. The virtual rank is unchanged and so is $p_1$. A source-independent, matrix-independent instanton factor cancels in the connected observable; the decoupled holomorphic trace factor also drops out for the reason specified in section 2.

Equivalently leave the $U(N)$ holomorphic insertion unchanged and use $D_s$ on the antiholomorphic side, with denominator $h_s=\langle D_s^2\rangle_N=\langle D_sD\rangle_N$. Its ratio is

```math
\frac{h_s}{h_N}=\sum_{r=0}^N(-1/N)^r. \tag{6.1}
```

One direct derivation pairs the leading $\prod_j(x_j-\bar x)$ with the determinant projection of section 4. Expanding in elementary symmetric functions and substituting
$p_j=(-1)^{j-1}v^j$ gives geometric sum (6.1). It is bounded away from zero for $N\ge2$.

In the added-eigenvalue term of (4.4) expand $D_s\Delta$ in Slater determinants of Hermites. Any component containing the constant column dies under adding a repeated constant column. Since the sum of degrees is at most $N(N+1)/2$, the sole nonvanishing component has column indices $1,\ldots,N$ and is proportional to $D$. The proportionality coefficient is $h_s/h_N$ by orthogonality. After normalisation the added-eigenvalue term is consequently still $U_{N+1}$. The $\Pi$ term remains one.

For the two fractions in (4.4), replace the normalised $D$ pairing with the unnormalised $D_s$ pairing, keep denominator $h_N$ until the last step, and represent the result by $\int P(t)$ and the fraction at $z$ averaged against two jointly Gaussian auxiliary variables $(t,z)$ of marginal variance $\sigma^2$ and correlation $\lambda=-1/N$. Indeed after removal of $\bar x$ their shifted variables are independent with variance $\sigma^2(1+1/N)$, just as in the trace-averaged insertion. The covariance cancels the variance of the common $\bar x$.

With $g_N=\mathcal P_Ng$ and $K(t,b)=\sum_{j=0}^NH_j(t)H_j(b)/h_j$, the finite-rank analogue of (5.1) prior to averaging $(t,z)$ is

```math
\frac{g_N(\alpha)K(t,\beta)-g_N(\beta)K(t,\alpha)}
      {\alpha-\beta}. \tag{6.2}
```

In the Vandermonde calculation retaining the extra row at $t$ places the coefficient row of $K(t,\cdot)$ in columns $0$ through $N$. The other $N-1$ monic rows remain divisible by $(\cdot-\alpha)(\cdot-\beta)$; reducing to the evaluations gives (6.2), with its sign fixed by the monic rows of degree one and zero. Conditional averaging of $t$ replaces each kernel by

```math
K_{\lambda,N}(z,b)=\sum_{r=0}^N\lambda^rH_r(z)H_r(b)/h_r .
```

For $N\ge10$, so that $|\lambda|\le1/10$, Cauchy–Schwarz and the Mehler formula at a small fixed positive diagonal weight, e.g. $1/10$, give

```math
|K_{\lambda,N}(z,z+iB)|\le C_1 e^{z^2/(8\sigma^2)}
```

locally uniformly in shifts (at fixed $\sigma>0$). The coefficient of $z^2/\sigma^2$ before absorbing the bounded linear term in the exponent is $1/11$.

Since $g(\alpha)=g(\beta)=0$, only the high-degree Hermite tail of the Cauchy kernel contributes to $g_N(\alpha),g_N(\beta)$. If $c_j$ denotes the coefficient in the orthonormal basis of $(t-\xi)^{-1}$, its Laplace formula gives

```math
|c_j|\le
  \frac{1}{\sqrt{j!}}\int_0^\infty(\sigma s)^j
         e^{-\mathrm{Re}C\,s-\sigma^2s^2/2}\,ds
 \le C_2(1+j)^d e^{-(\mathrm{Re}C-\epsilon/2)\sqrt j/\sigma}.
```

For the second inequality split the integral a little below $\sigma s=\sqrt j$; below this value Stirling gives exponential suppression in $j$, and above the split use the linear exponential bound and the remaining gamma integral. For the polynomial evaluated at complex argument, the real diagonal Mehler estimate and the Hermite translation binomial formula give

```math
|H_j(z+iA)|/\sqrt{h_j}
       \le C_3(1+j)^d e^{z^2/(4\sigma^2)+|A|\sqrt j/\sigma}.
```

Choose the shift neighbourhood with $\mathrm{Re}C-\max(|A|,|B|)>\epsilon>0$. The product series converges locally uniformly, gives the Cauchy kernel by completeness on the real line and analytic continuation, and its tail at $j>N$ is exponentially small in $\sqrt N$ times the stated $z$ factor. Multiplication by the $K_{\lambda,N}$ bound is integrable against the Gaussian. Thus (6.2) contributes $O(e^{-c_1\sqrt N})$ for some $c_1>0$ after averaging, with removable coincident divided difference and derivatives controlled by holomorphicity. The bounded factor $h_N/h_s$ in (6.1) is harmless.

This completes (4.1) for the traceless prescription at fixed positive $y$, and hence (1.1).

## 7. Independent exact checks

### 7.1 Taking weak coupling first at finite rank

The limit $\sigma\to0$ with fixed $N$ provides a separate algebraic probe that does **not** require interchanging it with the fixed-$y$ argument. The coefficient at zero order in $\sigma$ is the determinant projection of the homogeneous degree-$N$ piece. Orthogonality excludes lower-degree terms; higher ones and terms from normal-ordering the holomorphic insertion carry higher powers of $\sigma$. The summed fixed-point insertion is analytic at coincident zero eigenvalues by section 3.

The column Schur projection is obtained by substituting $p_j=(-1)^{j-1}v^j$ and taking $[v^N]$; this follows by expanding the determinant's antisymmetriser, or by representing the power sums through degree $N$ by the numbers $-v\omega^j$, $1\le j\le N$, where $\omega$ is a primitive $(N+1)$st root of unity.

Write $R_0(z)=(z+A)(z+B)/(z(z+C))$ and $r=AB/C$. With $B_0=1/R_0$, use the variables $x/i$ in this paragraph. The classical determinant pair and connected subtraction reduce the remaining calculation to

```math
J_N^{(0)}=\frac1r\mathrm{Res}_{z=0}
 R_0(z)^{N+1}[v^N t^N]\,
 \frac{B_0(z+v)[R_0(z+1/t)-1]}{1-vt}.
```

The factor $(1-vt)^{-1}$ comes from the antisymmetric projection of the classical generator; $R_0(z)^{N+1}B_0(z+v)$ gives the rational marked weight to degree $N$. To evaluate the diagonal, multiply $B_0(z+v)$ by the first $N$ inverse powers of $v$ in the expansion of $R_0(z+v)-1$ at infinity and take the constant term about zero. This truncation is

```math
R_0(z+v)-1-r\left(\frac{(-z/v)^N}{z+v}
                  -\frac{(-(z+C)/v)^N}{z+C+v}\right).
```

Extracting the residue and the two endpoint tails gives

```math
\begin{split}
 J_N^{(0)}={}&1+\sum_{j=0}^N\binom Nj\binom{2j}{j}
                         \left(-\frac{AB}{C^2}\right)^j
       -2\frac{B^{N+2}-A^{N+2}}{(B-A)C^{N+1}}. \tag{7.1}
 \end{split}
```

The removable value is taken at $A=B$. One way to see the sum is the angular average of $(1-4AB\sin^2(\theta/2)/C^2)^N$; it tends to zero for fixed positive shifts. The last term vanishes exponentially, and the derivatives needed in (3.6) tend to zero (on the angular integral use the same decaying factor times $N\sin^2(\theta/2)$). This verifies the large-rank answer in this opposite order of limits by exact algebra, not by assuming the interchange.

In particular the independently projected $U(N)$ weak coefficients are

| rank $N$ | $C_{1,N}^{(0)}$ | $C_{2,N}^{(0)}$ |
|---:|---:|---:|
| 2 | $-3/4$ | $-40/81$ |
| 3 | $-11/8$ | $-800/729$ |
| 4 | $-115/64$ | $-32440/19683$ |

The finite-rank ratios are not the limiting $3/2$. This checks that the large-rank conclusion has not been built into the finite fixed-point weights.

### 7.2 Finite-rank comparison

Three separately written routes were compared at finite rank and finite $y$:

- **Direct:** all coloured partitions with the weights (2.2) and character (2.3), Gaussian integration at tensor nodes, and the round limit taken as a circle average in $\delta$. This route does not use the off-round path $u=-\delta^2$ of section 3.
- **Reduced:** (3.5) with (4.4), (5.2), (5.3), and the formulas of section 6 for $SU(N)$.
- **Spectral:** the charge-$k$ Fourier mode of [2], PDF (10), (11), (33) for $U(N)$, with the overlap multiplied by $-2$. As printed in arXiv v1 and v2, (10) and its overlaps differ by this overall factor from the same paper's definition (7) and from its results. We find $-2$ from the one-loop and one-instanton terms of (7)–(8) for $U(N)$, from the terms of (12) that are rational in $N$ for $SU(N)$, and from the residues that give (25) and (28). The constant $C(N)$ needs the same factor. We read it as a normalisation slip in the printed overlap; (12), (25) and (28) are not affected. For $SU(2)$ we use the lattice sum of [11], (4)–(6) at $N=2$, with $C_D=\tfrac83\mathcal G_2$.

| Group, $k$, $y$ | Direct | Reduced | Spectral |
|---|---:|---:|---:|
| $U(2)$, 1, 1 | −0.610460731846 | −0.610460731847 | −0.610460731847 |
| $U(2)$, 2, 1 | −0.478640147576 | −0.478640147663 | −0.478640147544 |
| $U(2)$, 3, 1 | −0.024738859347 | −0.024738860147 | −0.024738859515 |
| $U(2)$, 4, 1 | −0.205520326806 | −0.205520327936 | −0.205520327286 |
| $U(3)$, 2, 1 | −1.04162488043 | −1.04162488126 | −1.04162488039 |
| $U(3)$, 3, 1.5 | −0.193565752184 | −0.193565753199 | −0.193565752376 |
| $U(6)$, 6, 0.8 | | −1.25094530109 | −1.25094530120 |
| $SU(2)$, 1, 1 | −0.813947642462 | −0.813947642463 | −0.813947642463 |
| $SU(2)$, 2, 1 | −0.638186863434 | −0.638186863551 | −0.638186863392 |

The published checks of [2] were at one instanton. This comparison also tests the modular reconstruction, and the use of the character of [4], at higher charge. It is numerical, it is not a proof of finite-rank equality, and the proof above does not use it.

A separate derivation, made without sight of this manuscript or of [2], reached (1.1), the exact weak coefficients above and its own finite-rank tables ([report](../precursor-review-20270102/A-BLIND.md)). Its 120 values for $U(N)$ and $SU(N)$, $2\le N\le4$, $1\le k\le4$ and $0.1\le y\le5$ agree with our formula to $5\times10^{-9}$, and the 60 for $U(N)$ agree with the spectral route to $2\times10^{-12}$. It works on the round sphere, where the derivative of the source multiplies a pole for $p\ne q$; that term first matters at $N=4$. At composite $k$ it verified the rectangle coefficients by computer only, so the argument for them is the one in section 3.

### 7.3 Reproduction files

From the repository root, with Python 3, SymPy, mpmath, NumPy and SciPy:
~~~sh
cd explorations/five-track-audit/g49-subleading/d425
python -B check_giant.py
python -B check_tail.py
python -B check_allk.py
cd ../precursor-review-20270102
python -B a_finite_rank.py
python -B a_rank_limit.py
python -B a_blind_compare.py
python -B a_recheck_spectral.py
python -B a_recheck_table.py
python -B a_recheck_bounds.py
python -B d_rectangle_formula.py
~~~
The first script extracts determinant projections in cyclotomic fields and tests the contour split, the added-rank identity and the exact weak coefficients. The second compares Gaussian projections with low-rank direct quadratures and the Laplace expression (5.2). The third tests the off-round and direct round limits of the inserted fixed-point sums against all coloured partitions through $(N,k)=(1,10),(2,7),(3,6),(4,4)$ at 90-digit working precision. The next two are from the adversarial review and use none of that code: the table above, and the approach to the limit. `a_blind_compare.py` compares the formula with the tables of the separate derivation. The three `a_recheck_` scripts come from a second referee. They test the factor $-2$, repeat the table by two new routes and check the bounds of section 5. The last compares the rectangle sum without sources with [3], (3.48). Finite checks do not replace the analytic bounds.

- [D425 source derivation GIANT](https://github.com/andrew-scorchsoft/physics/blob/main/explorations/five-track-audit/g49-subleading/d425/GIANT.md)
- [D425 source derivation RECTANGLES](https://github.com/andrew-scorchsoft/physics/blob/main/explorations/five-track-audit/g49-subleading/d425/RECTANGLES.md)

## 8. Meaning and limitations

The calculation independently reproduces the known leading modular Fourier coefficients from localisation itself, including arbitrary fixed positive instanton charge. It is especially useful as a check against assumptions about the higher-source determinant and a possible untested reliance on one-instanton data. No new modular function has been found; the entire finite-$N$ spectral formula of [2] is broader than our result and was not rederived. We also do not establish a joint limit of charge and rank, termwise summation over all charges, the zero-mode subtraction, or higher $N^{-1/2}$ coefficients. The theorem is conditional on the established round-sphere localisation and composite-source prescription.

There is a possible connection to D3 curvature. In [1,2,8] the maximal giant graviton is dual to a D3-brane in the compact geometry, and the order-$N^0$ coefficient is associated with a higher-derivative two-graviton interaction. If a physically normalised flat-brane coefficient is uniquely identified with this same charged integrated term, with no extra charged endpoint or flux contact, then the localisation coefficient is an independent input for the charge-two curvature weight. That identification is **not** established by (1.1).

In particular it requires taking a large-radius probe limit under the spacetime integration. The D427 research notes show that separated-point identities and pointwise limits alone do not justify this interchange: explicit analytic mathematical profiles can concentrate at the integration edges or the collision while tending to zero pointwise. Those profiles are not unitary SYM counterexamples. D428 identifies an exact positive transverse spin-zero finite-rank cylinder channel with relative energy $E\ge2$, yet the nonzero-charge Fourier-projected spectral measure is signed. The neutral measure cannot supply the needed uniform charged tail bound. Moving spectral levels can also have large total variation while their smeared charged contribution remains small. A uniform integrated-limit control, or independent direct flat-space calculation, is still required. These distinctions are documented at [D427](https://github.com/andrew-scorchsoft/physics/blob/main/explorations/five-track-audit/g49-subleading/d427/README.md) and [D428](https://github.com/andrew-scorchsoft/physics/blob/main/explorations/five-track-audit/g49-subleading/d428/README.md). The exact finite-rank sphere operator prescription does not admit arbitrary charged contact shifts, but this fact alone does not rule out physical endpoint concentration in the limit.

This standalone result is useful even if a proposed photon–graviton transfer is disproved. It provides an independent arithmetic/localisation check on the modular answer, not a proof of a UV scattering theorem. **What it leaves open.** Equation (4.4) also gives the next order formally. At fixed $y$ the $T_N$ terms are $O(e^{-c\sqrt N})$ for some $c>0$, and the rank derivative of the undressed expectation [3], (3.55), gives

```math
-\frac{4}{\sqrt{\pi N}}\,k\,\sigma_{-2}(k)\sqrt y\,K_1(2\pi ky)e^{2\pi ky},
```

the charge-$k$ mode of $-E(3/2;\tau)/(2\sqrt N)$ in [1,2]. We have checked this numerically but have not bounded the error. The next mathematical problem on the localisation side is such a bound, or an exact finite-rank proof that (4.4) equals the spectral formula of [2], normalised as in section 7.2, at every charge; the next physical problem for the flat dictionary is to bound or compute the full charged integrated endpoint difference.

## 9. Prior art and attribution

We credit the modular prediction and source definition to [1,2]; in particular [2] has an exact spectral expression and a finite-rank $U(N)$ formula. They verify the one-instanton sector directly for $N\le10$ and determine higher sectors using modular/spectral reconstruction. The fixed-point weight and higher-source virtual character come from [3,4], the multi-trace source prescription from [5], and the algebraic-geometric tools from [6,7]. The selection of rectangles without sources is a theorem in [3], Theorem B.1, where partial transpositions of the rectangles also contribute at the round point; on our off-round path they do not. Moreover [3], (3.48)–(3.60), expands the same sum without heavy sources at large rank for every charge, from a rectangle formula proved there for $1\times k$ and checked through $k=20$. The quantity $U_N$ of section 4 is the single-rectangle generating expectation of that undressed insertion, so (4.4) expresses the giant correlator through the rank increment of a known expectation plus two Cauchy-projection terms. Direct multi-instanton large-rank calculations also exist with a Wilson line [9] and, through five instantons, in an $\mathcal N=2$ theory without a determinant [10]. The contribution here is the calculation with **dressed determinant sources**, the analytic control of the summed continuation, the Hermite reduction and uniform limit including removal of the central trace. In searches of arXiv, INSPIRE, Zenodo and GitHub on 2 January 2027 we found no earlier derivation of the $k\ge2$ terms from the localisation integral itself ([search record](../precursor-review-20270102/D-PRIOR-ART.md)). This statement is not a priority guarantee. Chen, Jiang and Zhou [8] give an independent framework for giant-graviton dynamics and heavy-limit defect blocks but not the uniform charged endpoint bound needed here. The earlier papers should be consulted for the more comprehensive physical and modular results.

Andrew Lee Ward steered the research questions and asked for independent ways to test the instanton coefficient. AI agents developed the mathematical argument, wrote the checks and prepared this draft. Independent AI checks addressed the projection, rank limit, source derivative and regulator continuation, and a failed Gaussian contour-shift argument was discarded in D425. A later adversarial review by Claude agents re-derived every numbered equation, derived the result again without sight of the manuscript, and added the finite-rank comparison of section 7.2 and the credits to [3]. No specialist has reviewed this manuscript or proof.

## References

1. A. Brown, F. Galvagno and C. Wen, *Exact results for giant graviton four-point correlators*, [arXiv:2403.17263v2](https://arxiv.org/abs/2403.17263v2), PDF sections 3.1–3.3 and 6.1–6.3, especially (3.1), (3.23), (6.3)–(6.10) and (6.11)–(6.19); HTML numbers in section 6 are higher.
2. A. Brown, D. Dorigoni and C. Wen, *Giant graviton integrated correlators at finite coupling and all orders in 1/N*, Phys. Rev. Lett. 137, 101601 (2026); we used [arXiv:2603.20083v2](https://arxiv.org/abs/2603.20083v2), PDF eqs. (7)–(11), (25)–(28), (33)–(34), Appendix A (some equation numbers in arXiv HTML are offset; see section 1).
3. S. M. Chester, M. B. Green, S. S. Pufu, Y. Wang and C. Wen, *Modular Invariance in Superstring Theory From N = 4 Super-Yang-Mills*, [arXiv:1912.13365](https://arxiv.org/abs/1912.13365), section 3.3 and Appendix B.
4. F. Fucito, J. F. Morales and R. Poghossian, *Wilson loops and chiral correlators on squashed spheres*, [arXiv:1507.05426v2](https://arxiv.org/abs/1507.05426v2), (2.29)–(2.33).
5. A. Brown, C. Wen and H. Xie, *Laplace-difference equation for integrated correlators of operators with general charges in N = 4 SYM*, [arXiv:2303.13195v3](https://arxiv.org/abs/2303.13195v3), (2.12)–(2.13).
6. H. Nakajima and K. Yoshioka, *Instanton counting on blowup. I. 4-dimensional pure gauge theory*, [arXiv:math/0306198v2](https://arxiv.org/abs/math/0306198v2), section 2 and Theorem 2.11.
7. D. Edidin and W. Graham, *Localization in equivariant intersection theory and the Bott residue formula*, [arXiv:alg-geom/9508001v2](https://arxiv.org/abs/alg-geom/9508001v2), Theorem 2.
8. J. Chen, Y. Jiang and X. Zhou, *Defect approach to giant graviton dynamics*, [arXiv:2602.13570v1](https://arxiv.org/abs/2602.13570v1), sections 2–3.
9. S. S. Pufu, V. A. Rodriguez and Y. Wang, *Scattering From (p,q)-Strings in AdS5 × S5*, [arXiv:2305.08297](https://arxiv.org/abs/2305.08297), section 2.4.2, (2.42)–(2.49).
10. M. Billò, L. De Lillo, M. Frau, F. Galvagno, A. Lerda and P. Vallarino, *N = 2 Instantons at Large N*, [arXiv:2612.02647](https://arxiv.org/abs/2612.02647).
11. D. Dorigoni, M. B. Green and C. Wen, *A novel representation of an integrated correlator in N = 4 SYM theory*, [arXiv:2102.08305](https://arxiv.org/abs/2102.08305), (4)–(6).
