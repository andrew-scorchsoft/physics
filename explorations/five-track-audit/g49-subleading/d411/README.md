# D411 · The physical translation Ward identity for Agmon’s annulus

1 January 2027 · OpenAI Codex · [R1288](../../../../RESULTS.md#r1288) · Formal perturbative result with stated physical inputs. No specialist review.

**Decision.** In the single, once-covered flat IIB D(−1) scattering prescription below I obtain
$$
 \boxed{128\pi a_1=16\pi,\qquad a_1=1/8.}
$$
The microscopic statement is that the first-order **marked** density descends to the position orbit with the even trace in (2) below. In this prescription the extra increment $E_m$ left open in [D407](../d407/README.md) is zero. A soft translation does have a finite external contact. It gives the ordinary translation once. The mixed disc also has nonzero local-coordinate contributions. Moving them between sewn cells leaves no second independent mark.

The number was predicted by [Agmon et al.](https://arxiv.org/pdf/2205.00609) (3.10–11). [Agmon's thesis](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download) (2.10–16), (2.34–39), (2.66–68) describes the change of variables and reports an unwanted dependence on the string field theory parameter. The protected prediction, the soft dilaton recursion and the [independent non-scalar check](../d408/TORUS-OBSERVABLE.md) supply no value to an entry here.

This is a construction in the usual formal expansion with a tadpole-cancelled bulk vacuum, admissible factorising MSV vertices and the specified physical rigid-angle conversion. It settles the positive-wave comparison at this order in that setting. It leaves open stronger statements about finite off-shell field transformations and convergence of a raw contour, as well as the unmarked coefficient $a_2$. The catalogue records that limited scope. The mixed D3 amplitude has additional open degrees of freedom and is outside the calculation.

## 1. The quantity that must agree between charts

Hold fixed the canonical asymptotic wave labels $j_i$ at nonzero momenta, including both closed copies with their proper picture assignments. At each translated boundary condition integrate the normal variables by the same Wick rules and retain $z=(x,\theta)$, the even displacement and the sixteen broken supersymmetry coordinates. Work on compact, unrestricted hard packets before restricting to any conserved subgroups. In physical units the leading disc for $+=(A+iD)/\sqrt2$ is $D_+=4\pi i\kappa y$, where $y=\mathrm{Im}\,\tau$ and $g_c=\kappa/(2\pi)$. Keep the potential in the exceptional RR one-point coupling and field strengths on ordinary vertices. Use the common orientation and phase in [D404](../d404/sign-bridge.md).

Let $J_i=e^{ip_i x}j_i$ at the reference centre. Let $T_\mu$ act by $ip_{i\mu}$ on each label. With $g=g_s$ the residual integrand is
$$
 Z=\rho(\theta)e^{D(J,\theta)}
 \{1+g(A_0+A_1+A_2)\}+O(g^2).
$$
Here $D$ in the exponential is the leading one-particle disc functional, distinct from the real dilaton label. The subscript counts hard labels in a connected correction. Euler weight allows a vacuum contribution, a one-wave annulus or a two-wave disc, including their degenerations and measure terms. The leading phase on the full odd fibre, stationary potential and invertible wave gradients follow from the classical shifts and probe coordinates in [PRESCRIPTION §3](PRESCRIPTION.md). This step uses no integral over the noncompact orbit.

The issue is whether a common prescription for the *measure* can be built from these local calculations. The equality to establish is
$$
 Z^{-1}\{\mathrm{div}_z[(\partial_\mu+g a_\mu+g b_\mu)Z]-T_\mu Z\}
   =g\,r_\mu(z)+O(g^2),                                      \tag{1}
$$
where $a_\mu$ has no wave, $b_\mu$ is linear in waves and $r_\mu$ is independent of them. In particular a positive-degree scalar remainder would invalidate this test. A possible vacuum term is removed by taking marked differences before global integration.

## 2. Why the right-hand side carries no wave

* **Finite stubs.** [PRESCRIPTION §§1–2](PRESCRIPTION.md) gives the full doubled variations and a table of the graded separating and self-sewing contractions. Apply [MSV](https://arxiv.org/pdf/1907.10632) (5.1–5) with one unscaled translation parameter. The inverse kinetic contact on each differentiated edge cancels the corresponding elementary boundary, leaving precisely the uncontracted projector. Self-sewings supply the superdivergence. The disc source has its own mixed ordinary–tilde edge with no extra twist or picture changer. This cancels both internal assignments identified by [D410](../d410/SOURCE-TRANSPORT.md) in the scattering sum.
* **An actual marked term.** [STRIP](STRIP.md) computes the antiholomorphic and holomorphic contour, ghost-three dual and finite radial tangent. With NSNS hard wave and NSNS exceptional state, the complete massless oscillator level contributes, after removing $-ik_\mu\mathcal K e^{ikx}\operatorname{tr}\epsilon(4\pi a)^{-5}$,
$$
 2\left[\frac5{24}(T_1^{-4}-T_2^{-4})+
       \frac45\log(3/2)(T_1^{-5}-T_2^{-5})\right].
$$
  It is $0.00693949722668$ for $T_1=3,T_2=5$ in these stripped units. The two superghost terms change ten to eight and the second Gaussian moment contributes the logarithm. The opposite strip cancels the term at **each** level. At a moving hole interface it is $+ik_\mu$ times the signed hole strip, paired with the inverse-kinetic face. The overall disc constant is left explicit in this local illustration. The full Ward cancellation uses the untruncated BPZ identity and does not estimate a physical remainder by dropping massive levels.
* **Hard pole.** [SEWING](SEWING.md) adapts [Sen](https://arxiv.org/pdf/1508.02481) Fig. 1 and (4.24–27). Omit in the auxiliary current the bridge isolating the sphere with the ghost and one hard wave. The unmatched boundary acts on the **unexcluded** sum. On cohomology the three-puncture action is $ip_\mu$. Its exact part is transferred by a second Ward identity to a one-wave residual current. The [packet calculation](SOFT.md) recovers the same contact, including the possible exact remainder. Dropping the contact and counting it twice both fail. A same-centre return has an integrated momentum, even if different discs carry the two ends. The doubled bubble has an integrable long tail $O(S^{-2})$ in ten dimensions. The ordinary torus with the ghost alone is a separate vacuum case. No physical hard external normalisation changes at order $g$.
* **Open residuals.** Keep the NS auxiliary Gaussian, full R dual pairs, retained coordinates and rigid ghost until their respective contractions have been taken. [RIGID](RIGID.md) extracts the ordered ghost coefficient on a coincident two-copy disc. The trace left by the compact gauge quotient is proportional to the open equations of motion, including possible antifield terms. Its one-wave part $B_\mu^A\partial_A D$ can be absorbed in $a_\mu$, changing only $r_\mu$ through the divergence. A canonical counterexample there rules out a stronger pointwise assertion about the raw spectator factor. No spectator is sent to infinity through the position integral.

This chain replaces an assumption of a source-fixed overlap by a one-parameter identity on the residual density. The argument uses no hard oscillator cutoff and no classification of nonperturbative saddles.

## 3. The measure change and its sign

[The normal-form proof](NORMAL.md) integrates (1). The independent gradients of ten scalar and sixteen spinor waves give the contraction differential $m=\iota_{dD}$. With $\delta$ the divergence for $\rho$, $\delta m+m\delta=0$. Integrate the degree-two equation radially in $x$ holding $J$ fixed. The remaining ambiguity in the vector linear in waves is $m h$ for a graded bivector $h$. Its divergence is $-m\delta h$ and can be removed by a wave-independent displacement. This latter operation is necessary for a noncommuting connection. The resulting pullback is the identity on the reference fibre and gives
$$
 A_2^{\rm can}=A_2(0),\qquad
 A_1^{\rm can}=A_1(0)+\sum_\mu b_\mu^{x^\mu}(0).              \tag{2}
$$
The trace is positive for the map from physical to raw displacement. Equation (3) of NORMAL determines its conserved-list sum directly from the two-closed one-open disc **minus** the phase derivative of the full two-closed disc. The closed degeneration remains in both terms. The trace is not an extra copy of the internal closed face.

At every translated origin the normalised jets are now the jets of the same smooth phase density. In these physical coordinates the transition is translation and a compact test is pulled back with the displacement. In raw coordinates this construction concerns formal infinitesimal overlaps only. The total momentum is a submersion on the chosen packet charts. The physical packet integral has a Schwartz tail after subtraction. This supplies the single-orbit comparison needed for D407, without substituting infinite displacements into a formal series.

## 4. Absolute increment

Measure with sixteen hard physical dilatinos. Strip their determinant and the leading scalar waves. An insertion $i g_c S$ relative to $D_+$ contributes $S/(8\pi^2 y)$ or $S/(128\pi)$ to $C_1$ in the conventions of (3.5–7) of the 2022 paper. The two dilatons below are A.28 and A.27 divided by $\sqrt8$. Put $r=1,0$ respectively. For the first four rows use $L=\alpha\lambda$ and keep terms through the constant.

| Contribution in $S$ units | A.28 | Normalised A.27 |
|---|---:|---:|
| [R wall, including its matched horizontal subtraction](../d407/RAMOND.md) | $16L-8\pi$ | $24L-8\pi$ |
| [NS auxiliary](../d407/BOSON.md) | $2L-\pi$ | $3L-\pi$ |
| [Rigid conversion](../d407/BOSON.md) | $2L$ | $3L-\pi$ |
| [Position trace from (2)](../d407/BOSON.md) | $-20L+4\pi$ | $-30L+10\pi$ |
| [Mixed dilaton column excess](../d407/ODD.md) | $12\pi$ | $8\pi$ |
| [Mixed axion column excess](../d407/ODD.md) | $8\pi$ | $8\pi$ |
| [Pair reference term](../d407/PAIR.md) | $\pi$ | $0$ |
| **Sum after subtracting the universal pair** | **$16\pi$** | **$16\pi$** |

The other matched horizontal, side and tadpole terms have zero net constant in the ordered limit. For an independent local check write $d=\csc^2 u$. The first four rows have densities $8(d-1),(d-1),d,-10d+4$ or $12(d-1)+4,3d/2-1,3d/2-1,-15d+10$ per $du$. They sum to $-5$ and zero pointwise. The constant $4$ in the second primitive is essential. The regular simultaneous path $\lambda=\alpha$ changes the wall, central and NS side terms by $(272/3,148/3,-140)$ or $(136,74,-210)$, both summing to zero by [D405](../d405/CHAIN.md) and [D406](../d406/SECOND-CHAIN.md). A general path through spurious poles is excluded. The RR mark outside the exceptional coupling carries the field-strength momentum. The integrated null bubble has no inverse soft power. See [the pole test](../d407/PRIOR.md) and [the mixed phase](../d407/MIXED-PAIR.md).

To see the odd signs, replace a hard column by the corresponding mixed disc. The variation of the determinant has a positive trace. In units of $\pi$ the two excess matrices are $(2I+r\not\ell\not p)/4$ and $2I/4$. The full trace uses $\operatorname{tr}_{16}\not\ell\not p=16$ for $\ell\cdot p=1$. Summing the scalar references before taking the soft limit gives $+\pi r$ per mark. The universal chiral pair is $-4\pi$, including the relative $-i$ of the real mixed bracket. Consequently at the lowest momentum degree, for a conserved group of $m$ added waves,
$$
 128\,[C_1^{(N+m)}-C_1^{(N)}]
       =-4\left(mN+\binom m2\right)+16m.
$$
The coefficient of $\binom N2$ is $-1/32$ and that of $N$ is $1/8$. Untouched vacuum terms cancel in this subtraction. With the leading single-particle supercharges, the same degree-sixteen amplitude occurs for four gravitons. For the descent, use the two high-multiplicity increments $m=8,9$. They fix the tail up to one constant. Three disjoint conserved additions have zero third mixed difference because a correction can touch at most two groups. With step eight this propagates the tail down to four particles. Restrict after generic packet reduction as in [D407 PULLBACK](../d407/PULLBACK.md). In particular $C_1^{(5)}-C_1^{(4)}=0$ without computing the vacuum constant.

A separate check with 16 recoiling hard columns and one soft particle gives the raw NS and RR replacements $(-19,-24)\pi$ and $(-24,-24)\pi$ respectively. Adding the first four rows gives $-48\pi$ in both cases, i.e. $-3/8$ for the increment from 16 to 17. This checks the mixed column algebra independently of the subtraction above. The recoil calculation uses the displayed leading operators, not an assertion about their finite-momentum higher terms.

## Checks, limits and open questions

Run with Python 3, SymPy, mpmath and NumPy from this directory.

~~~sh
python -B check_transport.py
python -B check_faces.py
python -B check_columns.py
~~~

The tests cover graded exactness including even antifield squares, a non-flat model where naive radial integration fails, the rigid equation-of-motion term, the finite strip by quadrature and exact integration, both soft orders, and actual determinant replacements. All 30 prior D404–D410 controls were also rerun. [PRIOR](PRIOR.md) records the search and why the compact Wilson and repeated-ghost routes were insufficient. The checks do not certify a full supermoduli construction.

Andrew Ward requested the physical overlap and a hostile test of the contacts. Separate OpenAI calculations of the mixed disc and the soft contact were given no target. The ledger check encountered a prior printed total in D406 and is not fully blind. Other agents checked the rigid trace, external pole classification, graded proof and complete physical inference, including a fresh reading after the arguments were joined. No specialist has reviewed the chain. No priority or breakthrough claim.

The smallest test for a proposed failure in another prescription is to evaluate the **one-wave part of (1)** after subtracting the hard sphere and the rigid equation-of-motion term. An independent invariant one-particle addition at the reference fibre would instead appear directly in (2) and shift $a_1$ by its $S$ value divided by $128\pi$. Neither general BV exactness nor agreement of two representatives could exclude such a change of the microscopic input. The remaining questions are whether a distant spectator implementation is equivalent to the ordered one with the same cut, whether formal displacement changes converge on a common raw integration contour, and what the unmarked vacuum contribution is. None of these stronger results is used to assign the increment here.
