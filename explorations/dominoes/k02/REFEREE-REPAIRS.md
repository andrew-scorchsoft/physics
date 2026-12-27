# K02: hostile check of the repairs, and the prior-art search on the final results

**27 December 2026. Written by an AI agent that took no part in the proofs or the first two reports.** It read [PROOFS.md](PROOFS.md) as repaired, both earlier reports, and appendix B of [2612.35637](https://arxiv.org/abs/2612.35637) v1 in TeX. It checked the changed parts by hand and Theorem 2 in full. No specialist has checked any of this.

## Verdicts

| Part | Verdict |
| --- | --- |
| **Theorem 1**, repaired statement and steps 1 to 3 | **Holds.** All four reported gaps are closed. One phrase is missing in step 5, which wasn't changed. |
| **Theorem 2(a)**, when (A) holds | **Holds.** One sentence in the proof is garbled and needs replacing. |
| **Theorem 2(b)**, the discrete set | **Holds, inside the region.** The set can be infinite and pile up at the region's edge, and the bound depends on $\omega$. The statement should say both. |
| **Theorem 2(c)**, examples | **Holds.** |
| **Theorem 3(a)**, repaired parts | **Holds with a small fix.** The new definition of $\hat u$ cites a proposition that covers classical algebras only. |
| **Theorem 3(b)**, repaired parts | **Holds with a small fix.** (4) has lost a factor $\varepsilon$, which step 5 then uses. |
| **Fairness to the source** | **Fair.** |
| **Credit to others** | **Not yet right.** Part of Theorem 3 was already in print for quivers with equal SU($N$) nodes. |

None of the gaps below breaks a theorem. Nothing here meets the bar of a step forward in physics.

## Remaining gaps, with suggested wording

1. **Credit for Theorem 3 (serious).** PROOFS.md doesn't mention [2007.12604](https://arxiv.org/abs/2007.12604). It already has $N^2$, then $\log N$, then $O(N^0)$ for quivers of SU($N$) nodes at fixed $\tau$. Add after the statement of (b):
   > *What was known.* For su$(N)$ SYM the remainder is exact in 2212.11925. For toric quivers with equal SU$(N)$ nodes, González Lezcano, Hong, Liu and Pando Zayas (2007.12604, section on $\mathcal N=1$ theories) found that the $N\log N$ and $N$ terms cancel at large $N$ and fixed $\tau$. They argue the Jacobian's $O(N^0)$ remainder analytically for small $|\tau|$ and support it numerically beyond that. At small $\varepsilon$ and finite $N$, the polynomial and $\log\Gamma_Z$ are the known Cardy-like formula for the index (2103.15853, 2104.01464). Choi, Kim and Song (2309.07614, discussion) find it "tempting to conjecture" that the same prefactor is right beyond order $N^2$ for general theories. What we add is a formula at finite rank with the displacement $\delta$ included, for any semisimple algebra, and a bound on the remainder for B, C, D nodes, unequal ranks and two-index matter.

2. **A factor $\varepsilon$ is missing in (4) (minor).** Step 5 divides $\langle\alpha,\delta\rangle$ by $\omega$ and claims $Ce^{-k_0/\varepsilon}$. From (4) as printed you only get $C\varepsilon^{-1}e^{-k_0/\varepsilon}$, and the second-order term gets $\varepsilon^{-2}$. The true bound has the factor, because $f_a'$ is a derivative in $z$ and $dz=\omega\,dx$. Put $\frac{C\varepsilon}N$ for $\frac CN$ in all three parts of (4), and in the bracket after it:
   > at a point $x_j=0$ or $\frac12$, (4) with $\hat u/\omega$ on the right reads $|\delta_j|\le\frac{C\varepsilon}Ne^{-k_0/\varepsilon}\,|2\delta_j/\omega|=\frac{2C}Ne^{-k_0/\varepsilon}|\delta_j|$

   In step 2 write $|\delta_j|\le C\varepsilon/N$, and in step 5 write $\langle\alpha,\delta\rangle=O(\varepsilon e^{-k_0/\varepsilon}/N)\cdot\|\langle\alpha,t_*\rangle\|$.

3. **Which $\hat u$ (minor).** (a) is stated for every semisimple algebra, but the source's Proposition B.1 covers sums of classical ones. Also $\hat t$ is complex, so "in the alcove" needs a meaning. Replace the first sentence by:
   > Let $\hat u=\omega\hat t=\omega t_*+\delta$ be the solution of Theorem 1, step 2, with $\lambda=0$ (for classical algebras, also that of the source's Proposition B.1). We ask that $\delta$ is small enough that $\operatorname{Re}\hat t$ stays in the open alcove of $t_*$ and that $\hat t$ is the only solution in a fixed Weyl-invariant ball round $t_*$.

4. **The edge of the region in Theorem 2(b) (minor).** Inside the open sector the set is discrete. It need not be finite, or discrete once the edge is included. For our own counterexample the zeros at each $\ell$ lie on a circle touching the real axis at $0$, so they run into $\omega=0$ along the edge. Letting $\ell$ grow, they pile up all along the real axis and at infinity. For example $\ell=1$ gives $-0.27678+0.04973i$, $-0.15242+0.01475i$, $-0.01069+0.00007i$. Suggested statement:
   > (A) holds at every $\omega$ in the black hole region outside a set that has no limit point inside the region and doesn't depend on $N$. The set can be infinite, and can pile up at the edge of the region, at real $\omega$ or at infinity. The bound $\kappa_\infty$, and how large $N$ must be, depend on $\omega$. Both can be chosen uniformly on any compact set that avoids the bad points.

   The last sentence follows by running the proof of (a) along a sequence $\omega_N\to\omega$. At one given $N$ the matrix can still be singular elsewhere: (b) says only that such points leave every such compact set as $N$ grows. Also say that each sheet $\eta=\pm1$ has its own region.

5. **The sentence about columns in the proof of (a) (minor).** "Each column of $T_N$ sums to $O(1/N)$ of its scale" isn't clear, and undersells the fact. The sum that matters runs over the output node. Replace by:
   > Subtracting node averages changes nothing at this order. On a unitary node the grid is exact, so for each fixed column the sum of the smooth, mean-zero kernel over that node's grid is exponentially small in $N$. The leftover pieces are already $O(1/N)$ in the row-sum norm, and taking an average doesn't raise that norm.

6. **The projector in Theorem 3, step 6 (cosmetic).** The trace-norm repair is right. The lower bound also needs the inverse on all of $\mathbb C^N$, not only on mean-zero vectors. Add:
   > Extended by the identity on constant vectors, the inverse has row-sum norm at most $2\kappa_\infty+1$ (on unitary nodes the projector has norm at most 2).

7. **Theorem 1, step 5 (cosmetic).** It says only that no $\theta_0$ factor vanishes. Add: "The zeros of $\tilde\Gamma$ also have integer real part, so no matter factor vanishes, and $\hat t_\lambda$ is exponentially close to $t_*$."

8. **"Ranks proportional to $N$" (cosmetic).** The proof of (a) uses only that $P_b/P_a$ converges. Say so, since so$(2N+2)\oplus$sp$(N)$ isn't exactly proportional.

## Were the reported gaps closed?

| Report | Gap | Closed? |
| --- | --- | --- |
| 1 and 3 | Orbit too big; link to the conjecture; Weyl-invariant ball; two unstated facts | Yes, all four |
| 1 and 3 | Remainder is $C\varepsilon^{-1}e^{-k_0/\varepsilon}$ | Yes. $A_\ell,A'_\ell$ are the only source of $1/\varepsilon$, once item 2 is fixed |
| 1 and 3 | Which $\hat u$; shifts along 1 | Shifts yes, definition nearly (item 3) |
| 1 and 3 | Exceptional $\ell$ | Yes. $P_a\mid2\ell$ covers every character in the class |
| 1 and 3 | $f_a$ and (4) | Yes, apart from the factor in item 2 |
| 1 and 3 | Points at $0$ and $\frac12$ | Yes |
| 1 and 3 | Projection in step 6 | Yes for the trace norm; add item 6 |
| 2 | Block symbol; Mamroud and Benini credit; $\det F'(0)$ rather than $H$; theory free at low energies; small points | Yes. The quotation matches the TeX |
| 2 | Discrete set | Yes, with item 4 |

## What was checked by hand

- **Shifts along 1.** The stabiliser of $\hat u$ has one element for each $z\in Z_{\rm mat}$ along $\omega$ and none along 1. A nontrivial centre element of su$(N)$ has a coordinate of size at least $\max(\frac kN,1-\frac kN)\ge\frac12$ modulo $Q^\vee$. So the orbit has $|Z_{\rm mat}||\mathcal W|$ points.
- **One function $f_a$ for all $j$.** The corrections needed at $k=j$, one representation at a time:

  | Matter | Correction to the sum over all $k$ |
  | --- | --- |
  | su$(N)$ adjoint | none, $R(\Delta)-R(\Delta)=0$ |
  | su$(N)$ symmetric, antisymmetric | $+R(2z)$, $-R(2z)$ |
  | B, C, D adjoint and two-index | multiples of $R(2z)-R(-2z)$, and $R(z)-R(-z)$ on B |
  | Bifundamental, any pair of node types | none, the partner is on another node |
  | Fundamental | none: one term $R(z)$, or $R(z)-R(-z)$ on B, C, D |

  Every one has period $\omega$, and every one is odd on B, C and D.
- **Fundamentals keep the bound.** A fundamental adds a single term of size $O(1)$ to $f_a$, and $\omega R'=O(e^{-k_0/\varepsilon})$. So $|\delta_j-\delta_k|\le\frac{C\varepsilon}Ne^{-k_0/\varepsilon}\|x_j-x_k\|$ survives, as long as their number is fixed.
- **$\delta_j=0$ at $0$ and $\frac12$** is right: an odd function with period $\omega$ vanishes at $0$ and $\omega/2$.
- **Theorem 2(a), both directions.** Rows and columns belonging to points at $0$ and $\frac12$ vanish exactly in the odd kernel, so those points do no harm. The limit $g$ is periodic, is smooth because $g=-Tg$, and has mean zero on unitary nodes.
- **Theorem 2(b).** $a_I$ is linear in $\operatorname{Re}\omega/\operatorname{Im}\omega$ even for complex $\xi_I$. So the region is an open sector, hence connected (it may be empty). $\det S_\ell$ is analytic there because $|\tilde q|<1$ and the integer part of $a_I$ is constant.
- **Theorem 2(c).** The SYM product and both unitary blocks were derived again from $R'$, on both sheets. Laufer's identity in $s$ was proved with sympy.
- **Theorem 3(a), step 3.** The gaugini's share and the difference $\frac{\pi i}6(\omega-\frac\eta2)\dim\mathfrak g$ are right.

**Fairness.** The source lists (A) first among three "statements [that] are not proved", says it checked it "numerically for SYM", and says that "for each $N$ it can fail only at isolated values of $\omega$". PROOFS.md now says the same, and claims only the part the source leaves open.

## Numerical checks, written from scratch

- **(4), with fundamentals and two-index matter on a unitary node.** su$(N)$ with 3 antisymmetrics, 3 conjugates, 6 fundamentals and 6 antifundamentals, unequal flavour potentials, $N=6,12,24,40$, both sheets. The largest $N|\delta_j-\delta_k|e^{k_0/\varepsilon}/(\varepsilon\|x_j-x_k\|)$ levels off: 9.1, 10.0, 10.4, 10.6 at $\varepsilon=0.3$, and 16.5, 17.1, 17.4, 17.5 at $\varepsilon=0.9$ ($\eta=-1$).
- **(4) on a D node.** so$(2N)$ with 2 adjoints and 4 vectors, same ranks. All three ratios level off below 5.6. At $x_j=0$ and $\frac12$, $\delta_j$ is zero to $10^{-17}$.
- **Step 6.** The trace norm of $K^{-1}E$ times $e^{k_0/\varepsilon}$ levels off below 12 in both theories.
- **The $3\times3$ block.** su$(N)\oplus$so$(2N)$ with adjoints and bifundamentals, $N=8,16,32$: the block's three eigenvalues at $\ell=1$ are approached roughly like $1/N$, and the norm of the inverse settles at 1.45 and 1.79.

Not checked: ranks above these, a mixed quiver at a zero of its block, and parts of the proofs that weren't changed.

## Prior-art search on the final results

Done on 27 December 2026. Papers marked "searched" had their TeX searched for these statements, and weren't read line by line.

### (i) Exact formula, and no $N\log N$ or $N$ terms

**Partly KNOWN.** We found no earlier example of the finite-rank formula with the displacement included, or of the bound for B, C, D nodes, unequal ranks or two-index matter.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| [2007.12604](https://arxiv.org/abs/2007.12604) v5, its Bethe-ansatz sections read | For SU$(N)^{n_v}$ quivers at the basic solution, large $N$, fixed $\tau$: the order $N^2$ term, $\log(n_vN)$, a few explicit terms and $O(N^0)$. The $N\log N$ and $N$ terms cancel in print. In the Cardy-like limit: $N^2-1$, $\log(n_vN)$ and exponentially small corrections. | Other groups, unequal ranks, two-index matter, displaced solutions, finite $N$. For SYM it bounds the Jacobian for small $\lvert\tau\rvert$ with Gershgorin discs, and beyond that says "We have not been able to estimate" it analytically. The quiver case is called "an immediate generalization". |
| [2104.13932](https://arxiv.org/abs/2104.13932), searched | su$(N)$ SYM: a boxed total for a whole family of solutions, with the last determinant left implicit. | Other theories. |
| [2212.11925](https://arxiv.org/abs/2212.11925) | su$(N)$ SYM: exact, including that determinant. | Other theories. |
| [2103.15853](https://arxiv.org/abs/2103.15853), [2104.01464](https://arxiv.org/abs/2104.01464), [2012.15208](https://arxiv.org/abs/2012.15208) | The same polynomial and $\log\Gamma_Z$ at finite rank, for the index itself as $\varepsilon\to0$. 2103.15853 calls its solution an "educated guess", and says this isn't "a rigorous proof". | The contribution of one Bethe solution, fixed $\varepsilon$ at large $N$, the exact remainder. |
| [2309.07614](https://arxiv.org/abs/2309.07614), discussion | General $\mathcal N=1$ theories, SO and Sp included. Finds it "tempting to conjecture" that the prefactor is right at subleading orders in $1/N$ too, checks some of the order $N$ terms, and explains $\log\lvert Z\rvert$. | A proof. It uses matrix-model saddles, not the Bethe formula. |
| [2511.08468](https://arxiv.org/abs/2511.08468), abstract and search | Exact indices for every simple group, for **pure** SYM, from Macdonald identities. | Matter in the black hole region, Bethe solutions. |

2007.12604 has $\log(n_vN)$ where $\Gamma_Z$ gives $\log N$: they count shifts node by node. PROOFS.md may want a line on that, without making a fuss.

### (ii) Uniqueness of the solution over the origin

**The three-dimensional version is KNOWN. We found no earlier proof of the four-dimensional statement.**

- [2104.01464](https://arxiv.org/abs/2104.01464): for su$(N)$ at Chern--Simons level $\pm N$ "there is a unique gapped trivial vacuum".
- [2501.11665](https://arxiv.org/abs/2501.11665), section on Bethe vacua: for any simple group at supersymmetric level $K\ge h^\vee$, the Bethe vacua are the integrable representations at level $K-h^\vee$. At $K=h^\vee$ that leaves one. This is step 4 of Theorem 1 for the leading-order equations, so it should be cited there.
- [2608.18209](https://arxiv.org/abs/2608.18209), [2612.11902](https://arxiv.org/abs/2612.11902), [2612.14135](https://arxiv.org/abs/2612.14135): solution sets at low rank. PRIOR-WORK.md covers them.

What Theorem 1 adds is that the exact equations have one solution at each lattice point, that points on a wall contribute zero, and that slow approaches to the origin are covered. Suggested line for its remarks:
> The count in step 4 is the statement that $\mathcal N=2$ Chern--Simons theory at level $h^\vee$ has one Bethe vacuum (see 2501.11665, and 2104.01464 for su$(N)$).

### (iii) The bounded inverse, through the large-$N$ index matrix

**We found no earlier example** of the quiver matrix with modular transformed variables, or of its use to decide when the inverse is bounded. The parts that exist:

- [2212.11925](https://arxiv.org/abs/2212.11925): the likeness for su$(N)$ SYM. Now credited.
- [1207.0573](https://arxiv.org/abs/1207.0573) and [2509.12123](https://arxiv.org/abs/2509.12123): the ordinary index matrix for toric quivers, and its factorisation. 2509.12123 studies asymptotics in the ordinary variables and doesn't mention the Bethe Jacobian.
- [2007.12604](https://arxiv.org/abs/2007.12604): the quiver Jacobian as blocks, with only the leading term kept. It doesn't have the matrix. Our counterexample isn't a toric quiver, so it doesn't contradict them.
- [1908.01737](https://arxiv.org/abs/1908.01737) (searched): estimates $\log H\sim pN\log N$ for toric quivers, no more.

### Where we looked

- **INSPIRE.** Every paper citing 2612.35637 (none yet), 2612.11902 (5), 2608.18209 (4) and 2212.11925 (23), and the newest 40 of 51 citing 2103.15853, 40 of 50 citing 2012.15208 and 60 of 95 citing 2007.12604: titles only. Nine title and full-text searches, on $N\log N$ cancellation, the dual Coxeter number, the strange formula, integrable representations, multi-gravitons, Hagedorn growth and logarithmic corrections.
- **arXiv listings.** Eighteen searches. The broadest, "Bethe ansatz" with "superconformal index", gives 25 papers, and we looked at every title. Several narrow ones returned nothing, which is weak evidence.
- **Zenodo records API.** Nine searches. One record mentions "superconformal index", a table of Schur indices, and it isn't related.
- **GitHub.** Nine repository searches, nearly all empty. One repository, [n4-sym-superconformal-index](https://github.com/TheorySwampland/n4-sym-superconformal-index), was updated on 23 December 2026. We searched its text but didn't read it line by line. It has unrefereed work notes on N=4 SYM that use the su$(N)$ Bethe contribution from 2212.11925. We found nothing in it on other groups, quivers, uniqueness or (A).
- **Web.** Three searches, nothing new.

Still not opened: Kac--Peterson 1984, Kac's book, and the older papers citing 2007.12604. The source is six days old, so look for a new version before saying anything in public.
