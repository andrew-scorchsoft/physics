# Final comparison · two lengths on a finite patch

28 December 2026. Independent search after the [nonlinear formula](INTERVALS.md) and the [coverage and sampling argument](BLIND-CFT.md). The priority test is whether someone already recovered the Hill potential from two nonzero fixed separations on a finite interval, with both endpoints constrained to translate together. A theorem in different variables would count.

## The width already has a linear precedent

**KNOWN at the linear level.** For a smooth vacuum tangent $f(x)=x+\lambda v(x)$ set $q=-v'''/2$. For endpoints $a=t-r,b=t+r$, the first variation of $\log(D_{ab}/(b-a))$ is

$$
 \frac{v(b)-v(a)}{2r}-\frac{v'(a)+v'(b)}2
 =\frac1{2r}\int_{-r}^{r}(r^2-u^2)q(t+u)\,du.
$$

Integrate by parts twice. For constant unit $q$, both sides give $2r^2/3$ with $v=-x^3/3$. This kernel also follows by slicing a **three-dimensional Euclidean ball** perpendicular to its first axis. The ball integral of $(x,y,z)\mapsto q(x)$ is $2\pi r$ times this reading at first coordinate $t$.

On a ball of radius $W/2$ centred at $(W/2,0,0)$, translated intervals of lengths $L,2L$ therefore provide every such ball integral at radii $L/2,L$. [Berenstein and Gay, p. 268](https://api.drum.lib.umd.edu/server/api/core/bitstreams/a207ab9b-ea94-44a9-be74-539a1e8ad7c5/content#page=3) cover the strict inequality $W>3L$. [Volchkov, §1, Theorem 1(1)–(2), p. 784](https://www.mathnet.ru/eng/sm43) includes equality for smooth functions. Their excluded radius ratios come from pairs of positive zeros of $J_{3/2}$. Here those zeros solve $\sin x-x\cos x=0$ (also the Fourier numerator from the ball slices). At any such positive root $\sin(2x)-2x\cos(2x)=2x\sin^2 x\ne0$. Thus the classical result gives uniqueness on the whole patch for smooth tangents when $W\ge3L$. Continuity supplies the endpoints. Volchkov's existence result for smaller balls concerns general functions of three variables and by itself gives no example depending only on one coordinate.

This explains why the number three alone is weak evidence of priority. The finite-amplitude chord data are nonlinear. The local two-radii result does not supply the nonlinear inverse, construct exact chiral-state collisions below threshold or determine which points remain identifiable there.

## The other near matches

* [Sheikh-Jabbari and Yavartanoo, p. 4, (34)–(39)](https://arxiv.org/pdf/1605.00341#page=4) give the descendant entropy transformation. [Kinematic space, §2, (2.15)–(2.16)](https://arxiv.org/pdf/1808.10431#page=7) and [Ecker et al., §3.1, (3.1)–(3.4)](https://arxiv.org/pdf/1901.04499#page=6) recover stress with a derivative in one endpoint coordinate. A common translation mixes those derivatives. Merely reading two different lengths does not approximate that partial derivative.
* [Ovsienko and Tabachnikov, Theorem 2 and Lemma 3.4.1](https://arxiv.org/pdf/1312.3021#page=7) identify the determinant and Hill data of a full continuous frieze. [Tabachnikov, Lemma 1.2](https://arxiv.org/pdf/1808.08454#page=3) derives the Riccati relation for constant paired determinant. [The 2026 extension](https://arxiv.org/pdf/2603.19872) studies a different, third-order system. Its term *2-frieze* does not mean two measured separations.
* The closest geometric argument is [Bialy, Bor and Tabachnikov, §3.2, Theorem 4](https://arxiv.org/pdf/2010.02719#page=19). For a $\pi$-antiperiodic lift and constant shifted determinant at shift $\pi/3$, the proof relates three vectors and differentiates to force constant curvature. Section 3.3 exhibits flexibility for period two. The present variable chords, finite field of view and stress recovery use closely related elementary geometry. Credit that precedent even if the incomplete-data result survives review.
* [Nozaki et al., (3.6)–(3.8)](https://arxiv.org/pdf/1304.7100#page=6) give the linear Fourier response. [Seeber, Theorem 3.8](https://arxiv.org/pdf/2404.02770#page=9) gives relevant sampled differentiation rates. The contribution to check is attainment and a matching obstruction **within the nonlinear orbit**, including arbitrary deterministic adaptive interval choices for the lower bound. The exponent for noisy second differentiation is familiar.

## Scope and recommendation

Web and arXiv full-text searches included references and follow-ups to the above, kinematic space, QNEC, vacuum descendants, Liouville data on two parallel lines, continuous friezes, moving Dirichlet intervals, diagonal resolvents, Hill transfer matrices, centroaffine chords, local Pompeiu and two-radii inversion. I also searched recent weeks, indexed GitHub and Zenodo pages. Coverage is incomplete. In particular direct access failed for 2606.27915 and several late-2026 records flagged in [the first search](PRIOR-ADS.md). I found no earlier example combining the exact nonlinear finite-patch inverse, matching location-by-location ambiguity and finite error bound. This is a search finding, with priority unresolved.

**Worth writing** as a focused future note if the independent mathematical checks hold. A CFT researcher testing recovery with a fixed menu of interval entropies could use the sharp coverage map. An inverse-problems researcher could use the translated three-chord formula without CFT conventions. A prior result for variable shifted determinants with the same measurement restrictions would change that recommendation. Seek specialist checks of the state and regulator assumptions and the links to local inversion before claiming significance. The model supplies neither a bulk equation violation nor an experimental entropy meter.

**Open.** With no reference interval in a vacuum tail, can a finite set of tilted scans identify both chiral profiles and give a comparable stability bound?
