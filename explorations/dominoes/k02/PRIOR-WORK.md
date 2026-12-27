# K02: prior work and exact statements

Search done on 27 December 2026 by an agent that did not try to prove anything. Problems: Q0242, Q0243, Q0244.

**Source.** Eghrari, Fazzi, Krawczyk, "Black hole entropy from the Bethe--Cardy map", [2612.35637](https://arxiv.org/abs/2612.35637) v1, 21 December 2026. Formulas below are copied from the TeX of v1. Equation numbers are those of the v1 PDF, with the TeX label in brackets. Where a remark is ours and not the paper's, it says so.

## 1. Verdicts

| Problem | Statement | Verdict | Already in print |
|---|---|---|---|
| Q0242 | Uniqueness over the origin | **Open as stated, but the core is known.** We found no proof. | The source itself finds all zeros of the linear part. The count of regular weights is a lemma in math/0507610. What seems missing is the link between them. |
| Q0243 | Assumption (A), bounded inverse | **Open** beyond su(N). | su(N) SYM: all eigenvalues are known exactly (2212.11925). B, C, D and general matter: numerics only. |
| Q0244 | N log N cancellation | **Partly known.** | su(N) SYM: proved in 2212.11925, according to the source. The key product identity is in print for every simple algebra (2102.13462, Lemma 7.1). For B, C, D at small ε and fixed N, the finite term was found with matrix integrals (2012.15208). We found no version at fixed ε and large N. |

The source says a fourth thing is unproved: that this solution dominates the sum. K02 does not touch it.

## 2. Setting and definitions

**Theory.** A 4d N=1 gauge theory with semisimple algebra $\mathfrak g=\bigoplus_a\mathfrak g_a$ (no u(1) nodes), chirals $\Phi_I$ in representations $\mathcal R_I$ with R-charge $r_I$, and $p=q$. $L$ is the cocharacter lattice of the chosen global form, $\{v_i\}$ a basis of it, $u=\sum_iu^iv_i$, $\rho_i=\langle\rho,v_i\rangle$. $\Phi$ is the set of roots, $\rho_{\mathcal W}$ the Weyl vector, $h^\vee_a$ the dual Coxeter number. $\kappa^a$ is the invariant form of node $a$ with long roots of length squared **two**.

**Parameters.** $\operatorname{Im}\omega>0$, $\omega=\varepsilon\varpi$, $\varepsilon=|\omega|$, $q=e^{2\pi i\omega}$, $z=e^{2\pi iu}$. The black hole sheet is $\eta=\pm1$.

- (A.3) `eq:DeltaI`: $\Delta_I:=r_I(\omega-\frac\eta2)+\xi_I$.
- (A.6): $\mathcal T_a(\mathcal R_I):=2T_a(\mathcal R_I^a)\prod_{b\ne a}\dim\mathcal R_I^b$, with $T_a(\mathrm{adj})=h^\vee_a$ and $T(\mathbf N)=\frac12$.
- (A.7) for N=4 SYM: $\Delta_1+\Delta_2+\Delta_3-2\omega\in\mathbb Z$. On the black hole sheet it equals $-\eta$.

**Special functions.** The source does not spell these out. They are from the appendix of [2608.18209](https://arxiv.org/abs/2608.18209) (`eq:theta0`), by two of the same authors:

$$\theta_0(u;\omega):=(z;q)_\infty(q/z;q)_\infty,\qquad \tilde\Gamma(u;\omega)=\prod_{m,n\ge0}\frac{1-q^{m+n+2}/z}{1-q^{m+n}z},\qquad \theta_1(u;\omega)=i\,e^{i\pi\omega/4-i\pi u}(q;q)_\infty\theta_0(u;\omega).$$

**Index**, (A.4) `eq:int_formula`, with $\kappa_{\mathfrak g}=(q;q)_\infty^{2\operatorname{rk}\mathfrak g}/|\mathcal W_{\mathfrak g}|$:

$$\mathcal I=\kappa_{\mathfrak g}\int_{[0,1]^{\operatorname{rk}\mathfrak g}}\mathcal Z\prod_idu^i,\qquad \mathcal Z(u)=\frac{\prod_I\prod_{\rho\in\mathcal R_I}\tilde\Gamma(\langle\rho,u\rangle+\Delta_I;\omega)}{\prod_{\alpha\in\Phi}\tilde\Gamma(\langle\alpha,u\rangle;\omega)}.$$

**Bethe Ansatz equations (BAEs).** $Q_i=1$ for $i=1,\dots,\operatorname{rk}\mathfrak g$, where by (A.9) $Q_i(u)=\mathcal Z(u-\omega v_i)/\mathcal Z(u)$. On the black hole sheet, (B.1) `eq:Pbh`:

$$Q_i(u)=(-1)^{\langle2\rho_{\mathcal W},v_i\rangle}\prod_I\prod_{\rho\in\mathcal R_I}P(\langle\rho,u\rangle+\Delta_I)^{\rho_i},\qquad P(x):=\frac{e^{-\pi ix^2/(\omega-\eta/2)+\pi ix}}{\theta_0(x;\omega)}.$$

The vector multiplet enters only through the sign.

**What counts as one solution**, (A.11) `eq:Sgauge`: $\mathcal S_{\text{gauge}}:=(Z_{\text{mat}}(G)_1\times Z_{\text{mat}}(G)_\omega)\rtimes\mathcal W_{\mathfrak g}$. $Z_{\text{mat}}(G)$ is the part of the centre that acts trivially on matter; it shifts along the periods $1$ and $\omega$. A solution is *physical* if $\mathcal Z\ne0$ there.

**Bethe Ansatz formula**, (A.12) `eq:index-finite`, for isolated solutions:

$$\mathcal I=\kappa_{\mathfrak g}\sum_{\hat u}|\mathcal S_{\text{gauge}}(\hat u)|\,\mathcal Z(\hat u)H(\hat u)^{-1},\qquad H=\det_{ij}\Big(\frac1{2\pi i}\frac{\partial\log Q_i}{\partial u^j}\Big),$$

with $|\mathcal S_{\text{gauge}}(\hat u)|$ the size of the orbit of $\hat u$.

**Facts used**, (B.2) and (B.3):

$$\sum_{\rho\in\mathcal R_I}\langle\rho,v\rangle\langle\rho,w\rangle=\sum_a\mathcal T_a(\mathcal R_I)\kappa^a(v,w),\quad \sum_{\rho\in\mathcal R_I}\rho=0,\quad \sum_I\sum_\rho\rho_i\rho_j\rho_l=0,$$
$$\sum_I\mathcal T_a(\mathcal R_I)\xi_I=0,\qquad \sum_I\mathcal T_a(\mathcal R_I)(r_I-1)+2h^\vee_a=0.$$

**Tilde variables**, (B.4) to (B.8). Write $x=a+b\omega$ with $a,b$ real, $\{x\}_\omega=a-\lfloor a\rfloor+b\omega$, $\Delta_I=a_I+b_I\omega$. No $a_I$ is an integer. $s:=\operatorname{Im}\varpi$. "$\equiv$" means up to integer multiples of $2\pi i$.

$$\tilde q:=e^{-2\pi i/\omega},\quad \tilde y_I:=e^{-2\pi i\{\Delta_I\}_\omega/\omega},\quad |\tilde y_I|=e^{-2\pi s\{a_I\}/\varepsilon},\quad |\tilde q/\tilde y_I|=e^{-2\pi s(1-\{a_I\})/\varepsilon},$$
$$k_0:=2\pi s\,\min_I\min(\{a_I\},1-\{a_I\}).$$

**Splitting of theta**, (B.9) `eq:theta0exact` and (B.10) `eq:theta0tail`:

$$\log\theta_0(x;\omega)=\frac{\pi i}\omega\{x\}_\omega(1-\{x\}_\omega)+\pi i\{x\}_\omega-\frac{\pi i}{6\omega}(1+3\omega+\omega^2)-R(x),$$
$$R(x):=\sum_{\ell\ge1}\frac1{\ell(1-\tilde q^{\,\ell})}\Big(e^{-2\pi i\ell\{x\}_\omega/\omega}+e^{-2\pi i\ell(1-\{x\}_\omega)/\omega}\Big).$$

**BAEs between two walls**, (B.14) `eq:logQexact` and (B.15). A wall is where the real part $a$ of some argument is an integer. Where every argument $\langle\rho,u\rangle+\Delta_I$ stays in the same unit interval as $a_I$, this is exact:

$$\log Q_i(u)\equiv\pi i\langle2\rho_{\mathcal W},v_i\rangle+\frac{2\pi i}\omega\sum_aC_a\kappa^a(v_i,u)+\sum_I\sum_{\rho\in\mathcal R_I}\rho_iR(\langle\rho,u\rangle+\Delta_I),\qquad C_a:=\sum_I\mathcal T_a(\mathcal R_I)\Big(\{a_I\}-\frac12\Big).$$

**Black hole region**, (B.16): $0<-\eta a_I<1$ for all $I$. It holds when $0<r_I<2$ and the flavour potentials are small enough. There $C_a=\eta h^\vee_a$ (B.17). For N=4 SYM any generic $\Delta_a$ gives $C=\pm h^\vee$, with $\eta$ replaced by that sign (footnote there).

**Basic solution**, (1.11) `eq:basicsol` and (B.11) `eq:tbasic`: $u_{\text{basic}}=\omega\rho_{\mathcal W}/h^\vee$ on each node. That is, $u=\omega t$ with $\kappa^a(v,t)=\langle\rho^{(a)}_{\mathcal W},v\rangle/h^\vee_a$ for every $v$. Components from Table 2, orthogonal basis, in units of $\omega$:

| | $h^\vee$ | $x_i$ |
|---|---|---|
| $A_{N-1}$ | $N$ | $(N+1-2i)/(2N)$ |
| $B_N$ | $2N-1$ | $(2N+1-2i)/(2(2N-1))$ |
| $C_N$ | $N+1$ | $(N+1-i)/(2(N+1))$ |
| $D_N$ | $2N-2$ | $(N-i)/(2N-2)$ |

**What the paper proves.** $u_{\text{basic}}$ solves the BAEs up to terms nonperturbative in $\varepsilon$, for any such theory. It is exact for su(N) nodes of equal rank with adjoint and bifundamental matter. An exact solution $\hat u=u_{\text{basic}}+\delta$ exists for small $\varepsilon$ at every $N$ (Proposition B.1 i).

## 3. The three exact statements

### Q0243: Assumption (A) (section B.1.5, just before Proposition B.1; also Outlook, section 4)

> "The matrix $F'(0)$ is invertible, and $\|F'(0)^{-1}\|\leq\kappa_\infty$ for all $N$ large enough, with a constant $\kappa_\infty$ that does not depend on $N$."

**Scope.** The gauge algebra is a sum of classical algebras with ranks proportional to $N$. Matter is adjoint, bifundamental, two-index or fundamental. $\varepsilon$ is fixed, in the black hole region.

**The matrix**, (B.32) `eq:Fmap`. Use $u_j=\langle e_j,u\rangle$, with $\sum_ju_j=0$ on a unitary node:

$$F(\delta):=\delta+\frac{\eta\omega}{2\pi i}K^{-1}\mathcal R(\delta),\qquad \mathcal R_j(\delta):=\sum_I\sum_{\rho\in\mathcal R_I}\rho_jR(\langle\rho,u_{\text{basic}}+\delta\rangle+\Delta_I).$$

On a unitary node the node average is subtracted from $\mathcal R$. $K_{ij}:=\sum_ah^\vee_a\kappa^a(v_i,v_j)$ (B.29). In these coordinates $\kappa^a(v,w)=\gamma_a\sum_jv_jw_j$, with $\gamma=2$ for $C_N$ and $1$ otherwise, so $K$ is diagonal. Differentiating (our step):

$$F'(0)_{jk}=\delta_{jk}+\frac{\eta\omega}{2\pi i\,\gamma_ah^\vee_a}\sum_I\sum_{\rho\in\mathcal R_I}\rho_j\rho_kR'(\langle\rho,u_{\text{basic}}\rangle+\Delta_I).$$

**The norm** is $\|u\|:=\max_j|u_j|$ over all nodes, and the operator norm it induces (largest row sum).

**Known bounds**, with $y:=e^{-3k_0/(4\varepsilon)}$ and $z:=e^{-k_0/\varepsilon}$:

- (B.34) $\mu:=\max_j\frac1{4\gamma_ah^\vee_a}\sum_I\sum_\rho|\rho_j|\sum_k|\rho_k|$, with $\mu\le3$ for SYM and $\le\frac52$ for Laufer's theory.
- (B.36) $\|F'(0)-1\|\le16\mu z/(1-z)^2$. This gives the bound for small $\varepsilon$ only.
- (B.35) $L:=\frac{64\pi\mu}\varepsilon\frac y{(1-y)^3}$ and (B.37) $\|F(0)\|\le C_F\varepsilon/N$.

**What it buys**, (B.41): $\|\delta\|\le2\kappa_\infty C_F\,\varepsilon/N$ at any $\varepsilon$, for $N$ larger than $2/r_{\min}$, $2\kappa_\infty^2\varepsilon LC_F$ and $32\pi\kappa_\infty C_F\varepsilon/k_0$.

**Evidence in the paper.** Numerical, for SYM with B, C and D, both signs of $\eta$, at one set of chemical potentials (3.15). The paper also says that for each $N$ it "can fail only at isolated values of $\omega$".

### Q0242: uniqueness (section 3.1.4, last paragraph; also Outlook, section 4)

> "Some classes could not be followed all the way to the limit, so that uniqueness holds among those that could. We conjecture that the solution over the origin is unique, up to $\mathcal S_{\text{gauge}}$, at every rank."

**"Over the origin."** By (2.9) `eq:uexp`, $u(\omega)=u^{(0)}+\omega u^{(1)}+\omega^2u^{(2)}+\mathcal O(\varepsilon^3)$ as $\varepsilon\to0$ at fixed phase $\varpi$. The Bethe--Cardy map (2.21) sends the solution to $u^{(0)}$. Over the origin means $u^{(0)}=0$. The rank is fixed. The conjecture is about physical isolated solutions of N=4 SYM. The Outlook repeats it for Laufer's theory.

**Evidence.** Tables 6 and 7 (section D.3.3): $A_2$ to $A_5$, $B_2$ to $B_4$, $C_2$ to $C_4$, $D_2$ to $D_5$. Every limit in Table 7 equals $\rho_{\mathcal W}/h^\vee$. Not followed to the limit: 31 classes for $B_4$, 10 for $C_4$, 5 for $D_4$, 13 for $D_5$.

**Half the argument is already in the paper.** Footnote to section B.1.3, after (B.18):

> "Among the holonomies along $\omega$ it also vanishes at the $t$ obtained by adding to $\rho_{\mathcal W}$ in [(B.11)] any element of the lattice dual to $L$ (the character lattice of the chosen global form), and nowhere else."

"It" is the affine part of the BAEs. So the candidates are $t=(\rho_{\mathcal W}+\lambda)/h^\vee$. Credit the authors for this.

### Q0244: N log N cancellation (sections B.2.5 and B.2.7; also Outlook, section 4)

> "The terms of order $N\log N$ in [(B.58)] and in [(B.67)] must then cancel against each other. [...] Beyond su(N) SYM, [(B.75)] is a conjecture. A proof would start from the exact value of the product over the roots, $\prod_\alpha\tilde\Gamma(\omega t_\alpha;\omega)^{-1}$, on the basic solution."

**Proved in the paper**, (B.71) `eq:logIuhat`, at large $N$ and fixed $\varepsilon$: $\log\mathcal I_{\hat u}\equiv-\frac{4\pi i\,a(\hat\Delta)}{27}\frac{(2\omega-\eta)^3}{\omega^2}+\mathcal O(N\log N)$.

**Conjectured**, (B.75) `eq:sharp`, the same as (1.16):

$$\log\mathcal I_{\hat u}\equiv-\frac{2\pi i(2\omega-\eta)}{27\omega^2}\Big[(2\omega-\eta)^2(5a-3c)-9(1+2\omega^2)(a-c)\Big]+\log\Gamma_Z+\ldots$$

"with no term of order $N\log N$ or $N$, and dots that are nonperturbative in $\varepsilon$ and do not grow with $N$". Here $a,c$ are the exact trial central charges and $\Gamma_Z=|Z_{\text{mat}}(\tilde G)|$ (2.29), with $\tilde G$ the simply connected form.

**The pieces.**

- Jacobian, (B.66) and (B.67): $\frac1{2\pi i}\frac{\partial\log Q_i}{\partial u^j}=\frac\eta\omega(K_{ij}+E_{ij})$ with $E_{ij}:=\frac{\eta\omega}{2\pi i}\sum_I\sum_\rho\rho_i\rho_jR'(\langle\rho,\hat u\rangle+\Delta_I)$, so $\log H(\hat u)\equiv\operatorname{rk}\mathfrak g\log\frac\eta\omega+\log\det K+\log\det(1+K^{-1}E)$.
- (B.69): $|\log\det(1+K^{-1}E)|\le C''Ne^{-k_0/\varepsilon}$.
- Moving from $u_{\text{basic}}$ to $\hat u$, (B.65) `eq:Zshift`: $|\log\mathcal Z(\hat u)-\log\mathcal Z(u_{\text{basic}})|\le C\,N\log N\,e^{-k_0/\varepsilon}$.
- Prefactors, (B.70): $\log H$, $\log\kappa_{\mathfrak g}$ and $\log|\mathcal S_{\text{gauge}}(\hat u)|$ are each $\mathcal O(N\log N)$.
- Exact form for su(N) SYM, (3.13) `eq:mamroud`, up to terms exponentially small in $N$. Its tail is $\prod_{\ell\ge1}\big[(1-\tilde q^\ell)/((1-\tilde y_1^\ell)(1-\tilde y_2^\ell)(1-\tilde y_3^\ell))\big]^2$. This is a useful check on any general formula.

The matter part is already proved there.

## 4. Steps that look like textbook facts, with sources we opened

1. **Exactly one regular weight at level zero (Q0242).** Cellini, Möseneder Frajria, Papi, [math/0507610](https://arxiv.org/abs/math/0507610), section 2. Lemma 2.2 (label `taut`): $C_q\cap P=\{\rho\}$ if and only if $\frac{(\theta,\theta)}2(h^\vee-1)<q\le\frac{(\theta,\theta)}2(h^\vee+m-1)$, with $m$ the smallest mark. With $(\theta,\theta)=2$ and $q=h^\vee$ this is the count needed. Proposition 2.1 (label `fund`) says the weights on no wall form one orbit of the affine Weyl group. The same count at level $\ell$ is Beauville, [alg-geom/9405001](https://arxiv.org/abs/alg-geom/9405001), Lemma 9.3(c). Both hold for every simple type.
2. **The product over roots (Q0244).** Arakawa, van Ekeren, Moreau, [2102.13462](https://arxiv.org/abs/2102.13462), section 7, Lemma 7.1(1):
   $$\prod_{\alpha\in\Delta_+}2\sin\frac{\pi(\rho|\alpha)}{h^\vee}=|P/Q^\vee|^{1/2}(h^\vee)^{\ell/2},\qquad \ell=\text{rank}.$$
   They call it probably known, credit Kac--Peterson 1984 and Kac's book (we did not open those), and prove it. It also follows from Beauville's Lemma 9.7 with Remark 9.9 at level zero. We checked it numerically for $A_4$, B, C and D at several ranks up to 20, and all the exceptional types: agreement to about 13 digits.
3. **Determinant of $K$.** In a basis of $L=Q^\vee$, $\det K=(h^\vee)^{\operatorname{rk}}|P/Q^\vee|$. This is our one-line remark, from the Gram determinant of $Q^\vee$.
4. **Eigenvalues for su(N) (Q0243).** Mamroud, "The SUSY Index Beyond the Cardy Limit", [2212.11925](https://arxiv.org/abs/2212.11925), appendix on the Jacobian. A discrete Fourier transform gives every eigenvalue exactly at finite $N$, and the determinant tends to $\prod_k\big[\prod_a(1-\tilde y_a^k)/(1-\tilde q^k)\big]^2$. It relies on equally spaced points round a full circle. Its introduction also notes that the determinant "looks vaguely similar to the multi-graviton partition function" with modular transformed fugacities, and credits Francesco Benini for pointing it out. We missed that at first; [a referee](REFEREE-2.md) found it.
5. **Newton--Kantorovich.** The source uses it already and gets uniqueness of the zero near $u_{\text{basic}}$ on one branch of the logarithm. That is weaker than Q0242.

**Physics versions of the same facts.** Cassani and Komargodski, [2104.01464](https://arxiv.org/abs/2104.01464), section on SU(N)$_N$ dynamics: on this sheet the circle reduction gives N=2 Chern--Simons theory at level $\pm N$, which has "a unique gapped trivial vacuum". Amariti, Fazzi, Segati, [2012.15208](https://arxiv.org/abs/2012.15208): for USp(2N) and SO(N) SYM the $\varepsilon\to0$ index contains the $S^3$ partition function of Chern--Simons theory at level $\pm h^\vee$. Evaluated exactly, it leaves only a $\log2$ or $\log4$. So at leading order in small $\varepsilon$ the cancellation is known for these groups. The same authors propose the general formula in [2103.15853](https://arxiv.org/abs/2103.15853), as "strong evidence".

## 5. Traps for the sketch in LEADS.md

**All three**

1. **Use $h^\vee$ and $\rho_{\mathcal W}$, not $h$.** LEADS writes "h". With the Coxeter number the point is a different one (Kostant's principal element) for $B$, $C$, $F_4$ and $G_2$, and the identity has a different constant (Lemma 7.1(3) of 2102.13462). Table 7 gives $(\frac12,\frac16)$ for $B_2$, which is $\rho_{\mathcal W}/3$, not $\rho_{\mathcal W}/4$.
2. **Black hole region only.** Level zero needs $C_a=\pm h^\vee_a$. For SYM any generic $\Delta_a$ does this. For other theories, outside (B.16), $C_a$ can take other values or vanish, and the count changes.
3. **No u(1) nodes.** There $h^\vee=0$.

**Q0242**

4. **Weights on a wall.** $\rho_{\mathcal W}+\lambda$ with some $(\rho_{\mathcal W}+\lambda,\alpha)\in h^\vee\mathbb Z$ also solves the linear equations. A proof must show that the true solutions near them have $\mathcal Z=0$, or are not counted. Local uniqueness plus reflection symmetry looks like the way. Take care: [2608.18209](https://arxiv.org/abs/2608.18209) finds solutions fixed by a Weyl element that still contribute, when no root vanishes.
5. **From linear to exact.** The proof must cover any solution that tends to the origin, however slowly, and show that exactly one true solution belongs to each regular $\lambda$.
6. **It is a small-$\varepsilon$ statement at fixed rank.** It says nothing about uniqueness at finite $\varepsilon$, nor uniformly in $N$. $a_I$ must stay away from integers in the limit.
7. **Global form.** In the orthogonal basis for $C_N$ and $D_N$ the paper finds extra centre-odd classes whose contributions cancel (Table 6 caption). State which $L$ is used. The $D_5$ solution in Table 7 has one component shifted by $\omega$.

**Q0243**

8. **Tilde variables, and they swap with the sheet.** The "$y_a,q$" in LEADS must be $\tilde y_a,\tilde q$ at $\eta=-1$, and $\tilde q/\tilde y_a,\tilde q$ at $\eta=+1$. Only then does the product of the three equal $\tilde q$. We checked this numerically (section 6): the other choice gives wrong eigenvalues.
9. **Eigenvalues are not enough.** (A) is about the largest row sum, and $F'(0)$ for B, C, D is not exactly diagonalised by sines. A bound on eigenvalues, or in the ordinary Euclidean norm, does not give (A) without a further step.
10. **It is not a clean circle.** The points $\pm x_i$ miss, or repeat, up to two points of the grid for B, C, D, and the errors fall only like $1/N$. All large $N$ must be covered, not just a limit.
11. **Other matter may break it.** For quivers, unequal ranks (Laufer: $N$ and $2N$), two-index or fundamental matter, the limit is a matrix symbol. Its determinant could vanish at isolated $\omega$ that do not move with $N$, and there (A) would fail. That is our worry, not a known failure. The paper checked only SYM. [1207.0573](https://arxiv.org/abs/1207.0573) proves that the related large-$N$ index determinant factorises for toric quivers and says the general reason is not known. A result for SYM with B, C, D settles only part of (A) as stated.

**Q0244**

12. **Cancelling at $u_{\text{basic}}$ is not enough.** The move to $\hat u$ is itself bounded only by $N\log N\,e^{-k_0/\varepsilon}$ (B.65). A sharper bound is needed. The paper's numerics (figure 6) show this change growing linearly in $N$ for B, C, D.
13. **The conjecture is stronger than "no N log N".** (B.75) also says there is no term of order $N$, and that the rest does not grow with $N$. Say which version is being proved.
14. **The sine identity is only the $\varepsilon\to0$ part.** At fixed $\varepsilon$ the product of $\tilde\Gamma(\omega t_\alpha;\omega)^{-1}$ has a further tail. The factors $(q;q)_\infty^{2\operatorname{rk}}$ in $\kappa_{\mathfrak g}$ and $(\eta/\omega)^{\operatorname{rk}}$ in $H$ must be kept, since each is exponential in $N$.
15. **Lattice factors.** $\det K$ depends on $L$. Only its combination with $|\mathcal S_{\text{gauge}}(\hat u)|$ does not. The Weyl order cancels only up to the stabiliser of $\hat u$.
16. **At any $\varepsilon$ above the threshold it needs (A)**, because without it $\hat u$ is not known to exist.

## 6. Numerical checks of our copy

Not a proof of anything. For N=4 SYM at $\omega=0.9\,e^{0.4\pi i}$, both sheets, chemical potentials (3.15): $r=(0.62,0.65,0.73)$, $\xi=(0.021+0.013i,\,-0.017+0.019i,\,-\xi_1-\xi_2)$.

- (B.9) with (B.10), and (B.14) against (B.1) for $B_2$, $C_3$ and $D_4$ at a generic point: agree to about $10^{-15}$. (B.14) was tested along one coroot direction.
- Eigenvalues of $F'(0)$ against $\prod_a(1-Y_a^n)/(1-\tilde q^n)$, with $Y_a=\tilde y_a$ at $\eta=-1$ and $Y_a=\tilde q/\tilde y_a$ at $\eta=+1$. For $n=1$ in B, C and D the error is about $0.02$ to $0.03$ at $N=15$ and $0.005$ to $0.007$ at $N=60$.
- $\|F'(0)^{-1}\|$ in the row-sum norm: between $1.2$ and $1.5$ in all twelve cases.

## 7. What was searched

We found no proof of any of the three statements. Searched on 27 December 2026:

- **Citations (INSPIRE).** 2612.35637: none yet. 2612.11902: five papers. 2608.18209: four papers.
- **arXiv listings.** Combinations of Bethe Ansatz, superconformal index, dual Coxeter number, black hole, elliptic Calogero and Ruijsenaars, Weyl denominators. Only 2612.35637 matches "dual Coxeter number" with "superconformal index".
- **Zenodo, GitHub and the web.** No hit. The GitHub search returned zero for everything, so treat it as weak. Zenodo has nothing for "Bethe-Cardy".

Closest papers, opened in TeX and searched for these statements, not read line by line:

| Paper | What it has | What it lacks |
|---|---|---|
| [2612.11902](https://arxiv.org/abs/2612.11902) v2, Eghrari, Fazzi, Krawczyk | Complete solution sets at rank up to 4 (not $F_4$), $A_5$, $D_5$. | Uniqueness over the origin, large rank. |
| [2608.18209](https://arxiv.org/abs/2608.18209) v1, Fazzi, Krawczyk | Rank two in full, theta conventions, Weyl-fixed solutions. | Large $N$. |
| [2612.14135](https://arxiv.org/abs/2612.14135) v2, De Marco, Graffeo, Zanetti | BAEs as polynomials, link to Calogero--Moser vacua. | All three. |
| [2212.11925](https://arxiv.org/abs/2212.11925) v4, Mamroud | su(N) SYM: exact determinant and contribution. | Any other group. |
| [2609.20631](https://arxiv.org/abs/2609.20631), [2612.21856](https://arxiv.org/abs/2612.21856), [2612.06412](https://arxiv.org/abs/2612.06412), [2604.27066](https://arxiv.org/abs/2604.27066), [1501.05074](https://arxiv.org/abs/1501.05074) | Neighbouring topics. | All three. |

Not opened: Kac--Peterson 1984, Kac's book, and the other papers citing 2612.11902 (abstracts only). The source is six days old and its authors are active, so check for a new version before claiming anything.

**Added later the same day.** A referee [searched again](REFEREE-REPAIRS.md) on the final results and found three things we'd missed. [2007.12604](https://arxiv.org/abs/2007.12604) already has the cancellation of the $N\log N$ and $N$ terms for quivers of equal SU$(N)$ nodes. The three-dimensional version of the uniqueness count is known ([2501.11665](https://arxiv.org/abs/2501.11665)). The small-$\varepsilon$ formula at finite rank is in [2103.15853](https://arxiv.org/abs/2103.15853) and [2104.01464](https://arxiv.org/abs/2104.01464). It found no earlier example of the rest.
