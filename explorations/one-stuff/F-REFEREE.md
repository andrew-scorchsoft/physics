# Referee report on F: does a mismatched speed stop time?

D263 · 29 December 2026 · Claude Code agent, hostile referee and priority searcher. No specialist has checked this.

**Short answer.** The mathematics is right, and stronger than claimed for one real scalar. "Time stops" is the wrong reading: the odd scalar loses its freedom, while time can carry on. The physics is already published.

## 1. The brackets

I derived these myself. [f_ref_checks.py](f_ref_checks.py) checks the matter bracket (two dimensions, general metric).

- $\{h_2[N],h_2[M]\}=\kappa\int S^i(N\partial_iM-M\partial_iN)$, with $S^i=p\,g^{ij}\partial_jf$. This is a vector density, so $\partial_iS^i$ needs no connection.
- Metric cross terms cancel, as F says. The shift only adds $H[\mathcal L_\xi M]\approx0$, so it can't help.
- The condition is $(\kappa-1)(N\partial_iS^i+2S^i\partial_iN)=0$. Times $N$, that is $\partial_i(N^2S^i)=0$. The factor 2 is right.

**Independent check.** Write the preferred time as a scalar $T$ with no action of its own. Varying $T$ in species 2's action gives $(1-\kappa)\partial_i(N^2S^i)=0$ (checked in 1+1 dimensions). So the condition is the time field's own equation of motion.

## 2. A shorter, stronger proof

**PROVED (by me; needs a fresh reader).** On a closed slice, let $f$ be one real, single-valued scalar, with $f,p$ smooth and $N$ continuously differentiable. Then $\partial_i(N^2S^i)=0$ implies $N\,p\,\partial_if=0$ everywhere. No genericity is needed.

*Proof.* Measure $p$ against a fixed volume. Let $\theta_\epsilon(p)$ rise smoothly from 0 at $p\le0$ to 1 at $p\ge\epsilon$, with $|\theta'_\epsilon|\le C/\epsilon$. Multiply the condition by $f\theta_\epsilon$ and integrate by parts:
$$\int N^2p|\nabla f|^2\theta_\epsilon=-\int N^2f\,p\,\theta'_\epsilon\,\nabla p\cdot\nabla f.$$
Since $p\,\theta'_\epsilon$ is bounded and lives on $0<p<\epsilon$, whose volume tends to zero, the right side vanishes as $\epsilon\to0$. The left integrand is non-negative. Repeat for $p<0$. ∎

Zeros of $S$, surfaces $p=0$ and sign changes of $N$ no longer matter. I found no error in the flow-line proof.

**Flat infinity.** The proof still holds, using $f-f_\infty$ and normal fall-off.

**Where it fails.**

| Case | Why |
|---|---|
| Circle-valued scalar that winds | $f=x$, $p$ and $N$ constant: allowed |
| Two or more scalars, or a charged scalar | $S=\sum p_a\nabla f_a$ can circulate. $S=(\cos y,0)$ with $N=1$ is allowed at one instant |
| Steady rotation | $\partial_\phi$ of everything is zero, so $N(r,\theta)$ is free |

So the claim **does not** cover "matter" in general. F's remark that the same holds "if all matter agrees but gravity's speed differs" is unproved for more than one scalar.

## 3. Restricted data, not stopped time

The condition has two solutions: $N=0$, or $p\,\partial_if=0$. Physical theories keep $N>0$, so it's normally read as a constraint on the data. With $N>0$ over an interval of time, only two connected branches survive:

1. **Static:** $p=0$, and $N$ must solve $\kappa\,\partial_i(N\sqrt g\,\partial^if)=\sqrt g\,NV'$. More constraints follow.
2. **Clock:** $f=f(t)$ on each slice, with $Np/\sqrt g=\dot f$. This fixes the lapse up to relabelling time.

Mixed slices fail. Where $p\ne0$, $Np/\sqrt g$ is constant in space, so $p$ can't fall smoothly to zero with finite $N$.

In the clock branch every $\kappa$ term is at least quadratic in $\partial_if$. So $\kappa$ drops out of all the equations. The solutions are those of general relativity plus an ordinary scalar, sliced by constant $f$. They include expanding universes and gravitational waves. So a sensible smaller theory exists, and time runs in it. But species 2's odd speed can never be seen.

Insisting on free data gives $N=0$. That means the theory is inconsistent for those data. It isn't a prediction about time.

## 4. Is the limit $\kappa\to1$ discontinuous?

Yes for this bare theory: the allowed data are the same for every $\kappa\ne1$ and jump at $\kappa=1$. No for a completed one.

[Blas, Pujolàs and Sibiryakov, 1007.3503](https://arxiv.org/abs/1007.3503), section 5.3, give the time field $\chi$ its own terms and couple it to matter with strength $\beta$. The action is
$$\tfrac{M_P^2}{2}\left[\alpha(\partial_i\dot\chi)^2-(\lambda-1)(\Delta\chi)^2\right]-\beta\chi\,\partial_iT^{0i}.$$
Set $\alpha=\lambda-1=0$ and you get $\partial_iT^{0i}=0$, the linear form of F's condition. Their exchange amplitude (5.23) scales as $\beta^2/[\alpha\omega^2-(\lambda-1)k^2]$. My reading, with $\beta$ playing the part of $\kappa-1$: at fixed $\alpha,\lambda$ a small mismatch has a small effect. The jump needs the time field's stiffness removed first.

**Realistic theories.** Khronometric gravity has the extra field, so the claim doesn't apply. Their section 5.2 already says species-dependent couplings must be highly suppressed. In the Standard-Model Extension, the claim is one worked case of a known clash. Spontaneous breaking is already the standard cure.

## 5. Priority

I opened all of these.

| Source | What it has |
|---|---|
| [Barbour, Foster and Ó Murchadha](https://arxiv.org/abs/gr-qc/0012089), section VII, eq. (7.12) | The same condition, $(1-C)(N\nabla^i(\pi\nabla_i\phi)+2\pi\nabla^i\phi\,\nabla_iN)$. "They generate a secondary constraint", then "yet another". Concludes $C=1$ |
| [Carballo-Rubio, Di Filippo and Liberati, 1802.02537](https://arxiv.org/abs/1802.02537), section 5.1 | **Closest.** The mirror case: modified gravity with an ordinary scalar. Finds $P\partial_i\phi=0$, then the same two branches, $P=0$ or $\phi=f(t)$. Adds that "something similar would happen" for a scalar breaking diffeomorphism invariance in general relativity |
| [Kostelecký, hep-th/0312310](https://arxiv.org/abs/hep-th/0312310), section V C | The general clash, with Lorentz violation restricted to the matter sector. Includes general relativity |
| [Kostelecký and Li, 2008.12206](https://arxiv.org/abs/2008.12206), section II F | Explicit backgrounds in matter "typically" can't meet the no-go constraints if effects are to be perturbative. Conserved currents can escape, like the circulating cases above |
| [Bluhm, 1401.4515](https://arxiv.org/abs/1401.4515), section III | Either the symmetry returns or the solutions are restricted. That is the reading in section 3 here |
| [Henneaux, Kleinschmidt and Lucena Gómez, 0912.0399](https://arxiv.org/abs/0912.0399) | Vanishing lapse, all Hamiltonian constraints second class, for Hořava gravity alone |
| [Aoki, Lin and Mukohyama, 1804.03902](https://arxiv.org/abs/1804.03902) | A matter coupling makes the constraint second class. Homogeneous fields escape, and a preferred time cures it |
| [Anderson, 0711.0285](https://arxiv.org/abs/0711.0285), section 2 | Zero-momentum fields of other speeds are consistent but have "undersized solution spaces" |

The one small addition is the integral argument. Carballo-Rubio and coauthors want the bracket to vanish for all lapses. Section 2 needs one. I found no earlier example.

**Searched, 29 December 2026.** 48 arXiv abstract queries, four web searches and four Zenodo queries (a fifth timed out). On INSPIRE I scanned the titles citing 1802.02537 (42), Anderson (28) and 1301.6950 (34), plus the latest 100 of 156 citing Barbour and coauthors. I didn't check books or paywalled papers.

## 6. Safe wording

> Keep general relativity's local constraints, one lapse and no extra fields. Add one real scalar whose speed differs from gravity's. On a closed slice, preserving the constraints forces $N\,p\,\partial_if=0$. So wherever time runs, that scalar must be static or locally uniform on the slice, however small the mismatch. This is a simple case of the known clash between explicit Lorentz violation and gravity (Kostelecký 2004), and closely follows Barbour, Foster and Ó Murchadha and Carballo-Rubio, Di Filippo and Liberati. It shows the theory is incomplete, not that time stops.

**Delete:** "Time stops where the odd species flows", and any extension to general matter. Add "unless a time field is added" to "an almost-common speed doesn't give almost-Einstein gravity".

## Verdict

- **Correctness:** fine for one real scalar.
- **Interpretation:** wording, and serious. The headline reading is FALSE.
- **Priority:** implied, close to known. No earlier example found of the one-lapse integral step.
- **Would specialists care?** Barely. It's a footnote, not a paper.
- **Chance a further round gives something specialists would use: 4/100.**
- **Best next calculation:** can two scalars of equal odd speed keep a positive lapse over time, not just at one instant?
- **What would change my mind:** a theory people use that this rules out.
