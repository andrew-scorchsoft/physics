# K02: hostile referee report on Theorems 1 and 3

**27 December 2026. Written by an AI agent that took no part in the proofs.** It read [PROOFS.md](PROOFS.md) and the TeX of [2612.35637](https://arxiv.org/abs/2612.35637) v1 (sections 2, 3.1.4, A, B and D.3). Theorem 2 was not refereed: another agent has it, and it's assumed here. No specialist has checked this.

## Verdicts

| Theorem | Verdict |
| --- | --- |
| **1** (one physical solution over the origin) | **Holds with small fixes.** The argument is right. One phrase in the statement is wrong as written. |
| **3(a)** (exact formula) | **Holds with small fixes.** Every step was redone by hand. It agrees with a direct evaluation in six families of theories, five of which the author didn't test. |
| **3(b)** (the remainder doesn't grow with $N$) | **The bound uniform in $N$ holds. The stated size $Ce^{-k_0/\varepsilon}$ is false** by a factor $1/\varepsilon$. The right size is $C\varepsilon^{-1}e^{-k_0/\varepsilon}$. |

The headline survives: no term of order $N\log N$ or $N$, and an exponentially small remainder.

## Theorem 1: gaps

1. **The orbit in the statement is too big (minor, but false as written).** The set is limited to $|\langle\sigma,a\rangle|\le d$. A shift by a nonzero element of $L$ along the real period leaves that set, so the solutions can't "form exactly one orbit of $\mathcal W\ltimes(L+\omega L)$". *Repair:* they form exactly one orbit of $\mathcal W\ltimes\omega L$, so they're one point of the torus up to $\mathcal W$.
2. **The link to the source's conjecture isn't stated (minor).** The source asks for uniqueness up to $\mathcal S_{\rm gauge}$, which also contains shifts by $Z_{\rm mat}$. *Repair:* say that $\mathcal W$ and the lattice are already enough, so this is slightly stronger. $Z_{\rm mat}$ shifts along $\omega$ stay over the origin and land in the same orbit. Shifts along 1 leave the origin.
3. **Step 3 needs a Weyl-invariant ball (minor).** "Maps the solution in the ball to a solution in the ball" fails for a general ball. *Repair:* use the norm from $\kappa$.
4. **Two unstated facts (cosmetic).** $(v,w)_K\in\mathbb Z$ on $L$, needed for the shift by $\omega L$ and for "finitely many $\lambda$ modulo $L$": it equals $\sum_{\alpha>0}\langle\alpha,v\rangle\langle\alpha,w\rangle$. And $L$ must be a global form that the matter allows.

**Attacks that failed**
- *Large $u/\omega$ in the limit.* Only the real part $a$ enters the wall condition and the size of the exponentials. If $u\to0$ at fixed phase then $a\to0$, whatever $b$ does.
- *Short roots.* The walls are $(\alpha,\mu)\in h\mathbb Z$ for every root. The reflections generate $\mathcal W\ltimes Q^\vee$, and the top wall is the highest root, which is long. So $h^\vee$ and $\theta^\vee$ are right for B, C, F and G.
- *Products, and lattices that aren't products.* Each root lies in one factor, and $Q^\vee\subseteq L$ is all that's used.
- *Wall points with matter.* The poles and zeros of $\tilde\Gamma$ have integer real part, and matter arguments don't. So $\mathcal Z=0$ exactly on a wall and nowhere else.
- *Families.* The Jacobian is close to $K$ throughout the region, so every solution there is isolated.

## Theorem 3: gaps

1. **The size of the remainder is wrong (moderate: a stated claim is false).** The constants $A_\ell$ and $A'_\ell$ contain $-(\chi+\frac12)/\omega$, so they grow like $1/\varepsilon$. Step 2 of (b) drops this. At $\ell=1$ on SYM the character is $-1$, so $\mathcal T\approx|\{\Delta\}_\omega|\,\varepsilon^{-1}e^{-k_0/\varepsilon}$, and nothing cancels it. The source's own closed form for su(N) has the same factor, inside $1/\mathcal I_{\mathfrak u(1)}$.
   Numerically, $|\text{remainder}|\,e^{k_0/\varepsilon}$ for $B_3$ is 4.27, 4.38, 5.09, 6.03 at $\varepsilon=0.4,0.2,0.1,0.07$. For $C_4$, $\varepsilon\,|\mathcal T|e^{k_0/\varepsilon}$ at $t_*$ settles at 0.309, as predicted.
   *Repair:* write $C\varepsilon^{-1}e^{-k_0/\varepsilon}$, or $C_ke^{-k/\varepsilon}$ for any $k<k_0$, in the summary table, in (b) and in its step 2. The other terms (steps 3, 5, 6) do obey $Ce^{-k_0/\varepsilon}$. Nothing about $N$ changes.
2. **(a) doesn't say which solution $\hat u$ is (minor).** The orbit count uses "local uniqueness" and a small displacement. Neither is known for an arbitrary solution of (2) at finite $\varepsilon$. *Repair:* define $\hat u$ as the solution of the source's Proposition B.1, and ask that $\delta$ is small enough that $\hat t$ stays inside the alcove of $t_*$. That holds for small $\varepsilon$, or for large $N$ by (4). For shifts along 1, add the reason: $wa-a$ is small, while a nontrivial centre element has a coordinate of size at least $\frac12$ modulo $Q^\vee$ on every classical node.
3. **The exceptional $\ell$ are missed (minor).** Two-index characters contain the vector character at $2\ell$, so the exception is $P_a\mid2\ell$, not $P_a\mid\ell$. The same goes for the adjoints of B, C and D. For example, the symmetric character of su(24) at $\ell=12$ is 12. *Repair:* use $P_a\mid2\ell$. These terms carry a factor $e^{-P_ak_0/2\varepsilon}$ or smaller, so the bound stands.
4. **$f_a$ in step 4 is loosely defined (minor).** Read literally, "replace $\hat u_j$ by $z$" gives a function that depends on $j$, and (4) compares two values of $j$. *Repair:* let the sum run over all $k$, including $k=j$, and correct by multiples of $R(\pm2z+\Delta)$. For the adjoint of su(N) the extra terms cancel. For B, C, D and two-index matter this gives one function for all $j$, odd on B, C and D.
5. **Points exactly at $0$ or $\frac12$ (minor).** "If the distance is zero, so is the left side" is asserted. *Repair:* with $\hat u$ on the right, (4) reads $|\delta_j|\le\frac CNe^{-k_0/\varepsilon}|\delta_j|$ there, which forces $\delta_j=0$ once the factor is below 1. Flipping that coordinate, plus local uniqueness, gives the same.
6. **Unitary nodes in step 6 (minor).** The determinant is over the mean-zero subspace, but the bound is written on all of $\mathbb C^N$. *Repair:* projecting doesn't raise the trace norm. The projector is bounded in row-sum and column-sum norm and commutes with $K$, so the transpose argument goes through with constant $2\kappa_\infty+1$.
7. **Wording (cosmetic).** In (a) step 3, "the matter's quadratic term differs from its share of $P$ by nothing" contradicts the next sentence. The matter's cubic and linear terms equal its share of $P$. The quadratic term is the extra $\frac{\pi i}6(\omega-\frac\eta2)\dim\mathfrak g$. In (b), "every $N$" should leave out so(3), where $h^\vee=2N-1$ fails.

**Steps redone by hand and found right**
- $\partial_xV=R$, and $(\partial_x+\partial_\omega)V$ reproduces the source's $A_\ell,A'_\ell$ exactly.
- The leftover $-\frac1\omega\nabla_{\hat u}\mathcal V$, and its cancellation through (2).
- The polynomials. Per positive root: $-2\pi i\omega t^2+\pi i-\frac{\pi i}{3\omega}-\frac{\pi i\omega}3+\log4\sin^2\pi t$. All the totals in step 3 follow, with the phase $\frac{\pi i\eta}2\dim\mathfrak g$. The quadratic part sums to $-\frac{\pi i\eta}{\omega^2}(u,u)_K$.
- $\det K$ on $Q^\vee$ against the product of sines, with short roots.
- $g_j=\cot2\pi x_j$ for B and D, $-\cot2\pi x_j$ for C, and $0$ at $x_j=0,\frac12$. So the claim $|g_j|\le C/\|2x_j\|$ holds.
- The trace-norm bound and the lower bound on the determinant.
- Unequal su ranks: the only effect is at $P_b\mid\ell$, with weight $e^{-P_bk_0/\varepsilon}$.

## Numerical checks

Written from scratch, without using or running `check_formula.py`. One code takes any list of weights. It solves the BAEs by Newton's method on the infinite products, in double precision, at phase $0.4\pi$. The scripts are in [referee-code/theorems-1-3](referee-code/theorems-1-3).

**Exact formula (3), direct against formula.** $\varepsilon=0.4$ and $0.9$, both sheets, 52 cases. All agree to $2\times10^{-13}$ or better, modulo $2\pi i$.

| Theory | Ranks $N$ | Why |
| --- | --- | --- |
| Laufer, su(N)+su(2N) | 2, 3 | unequal ranks, $a\ne c$ |
| sp(N), adjoint, 2 antisymmetrics, 8 fundamentals | 2, 3, 5 | two-index and fundamental matter, $\Gamma_Z=1$ |
| su(N), adjoint, symmetric and antisymmetric pairs | 4, 5, 6 | two-index matter on a unitary node |
| so(2N+2)+sp(N), adjoints, 2 bifundamentals | 2, 3 | orthosymplectic quiver |
| $G_2$ SYM | | exceptional, short roots |
| $B_N$ SYM | 2, 5 | control |

$\Gamma_Z$ goes in by hand on both sides, here and in `check_formula.py`, so neither run tests it. It was checked separately on so(6)+sp(2): for each of the four elements of $Z_{\rm mat}$, exactly one of the 192 Weyl elements undoes the shift along $\omega$, and it fixes $\delta$.

**Growth with $N$**, $\varepsilon=0.9$, $\eta=-1$. Sizes of the four terms of the remainder at the smallest and largest $N$ run:

| Theory | $N$ | $\mathcal T$ | $(\delta,\delta)$ | sines | $\log\det$ |
| --- | --- | --- | --- | --- | --- |
| so(2N+2)+sp(N) | 3 to 20 | 0.135, 0.136 | 0.0016, 0.0016 | 0.080, 0.180 | 0.331, 0.234 |
| sp(N) with fundamentals | 4 to 32 | 0.406, 0.403 | 0.047, 0.047 | 0.244, 0.280 | 0.326, 0.335 |
| su(N) two-index | 6 to 40 | 0.068, 0.067 | $7\times10^{-5}$, $4\times10^{-5}$ | $5.5\times10^{-4}$, $5.2\times10^{-4}$ | 0.210, 0.215 |
| Laufer | 3 to 12 | 0.130, 0.130 | $2\times10^{-5}$, $2\times10^{-16}$ | $2\times10^{-4}$, $7\times10^{-15}$ | 0.219, 0.219 |

The terms that move do so in shrinking steps. $N|\langle\alpha,\delta\rangle|/\|\langle\alpha,t_*\rangle\|$ stays below 0.81, as (4) says, and the trace norm of $K^{-1}E$ stays below 1.14.

**Theorem 1**, $\varepsilon=0.25$, both sheets: $G_2$, $B_2$ and su(3) SYM, and sp(2) with antisymmetrics and fundamentals. For $B_2$ and su(3), also a larger $L$. We ran Newton from every lattice point modulo $L$. The points with $\mathcal Z\ne0$ always formed one orbit. For $G_2$ it's 12 of 48, and for sp(2) 8 of 36. At the rest the vector factor vanished, to $10^{-25}$ or smaller. Of 150 random starts per case, 136 to 150 landed in the region, and none gave a solution missing from the list.

## Not checked

- Theorem 2, and (A) itself. Part (b) at fixed $\varepsilon$ rests on (A).
- Ranks above those in the tables, other phases of $\omega$, and spinor matter, which the class leaves out.
- Whether anyone has published this already.
