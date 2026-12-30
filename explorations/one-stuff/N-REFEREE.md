# Referee: does exact lattice gravity demand exact boosts of matter?

D260 · 29 December 2026 · Claude Code agent, hostile referee and priority searcher. No specialist has checked this. Read here: [A-DRESS.md](A-DRESS.md) only. Checks: [`n_ref_checks.py`](n_ref_checks.py).

**Answer.** The no-go survives with narrower wording. One listed way out is FALSE. The no-go covers exact, continuous-time, first-class rules expanded about flat space. It doesn't cover gravity emerging only at long wavelength.

## Verdicts

| Item | Correct? | Prior status |
|---|---|---|
| Lemma 1 | Wording | Method known; lattice use implied |
| Theorem 2 | Wording: needs a self-adjoint boost and an infinite lattice | Maths known; lattice-gravity use implied |
| Theorem 3 | Fine for one smooth band; new proof below | No earlier example found |
| Theorem 4 | Wording: strictly local charges only | Input known; no earlier example of the link found |
| Way out 2 ($1/r$ tails) | **FALSE** | – |

## 1. Lemma 1

**Order counting holds.** At order $\kappa$ a silent pair gives $L(f_0)=0$, so $f_0$ is silent. At $\kappa^2$, $f_1L$ always carries a field. Quantum ordering adds only $[f_1,L]$, a pure number if $f_1$ is linear in $h$. So closure is up to a constant.

**State these limits.**

- **No field–matter term at order $\kappa$.** A term $h\,\phi$ or $\pi\,\phi$, linear in matter, has a bracket that is quadratic in matter. That could cancel a miss, so it is a real loophole. Terms $h\phi\phi$ give only four-matter pieces classically.
- **$f_0$ must not depend on matter.** Otherwise non-linear closure is possible.
- **Finite lattices.** Linear functions don't fit on a torus, so Theorem 2 doesn't follow for one fixed torus. *Repair (PROVED):* finite-range, translation-invariant rules that close on a torus much larger than their range close on the infinite lattice too, because the bracket is a local identity.
- **Infinite lattices.** $L(\xi)$ for linear $\xi$ is a boundary term, not zero (in general relativity, the mass). Its bracket with anything local vanishes, which is all the lemma needs.
- **"Only physical states need close" doesn't help.** The miss must then kill physical states. For one particle it is $(P'(k)-1)\psi=0$, which removes moving matter. Second-class rules leave extra graviton modes.

## 2. Theorem 2

**The boost must be self-adjoint.** Without that the proof fails. *Counterexample:* on the interval $(0,1)$, multiplication by $x$ is bounded, and $-i(x\partial_x+\tfrac12)$ obeys the same algebra on functions vanishing at the ends. Finite-range matter is safe: matrix elements of $K$ grow only linearly with distance, so $K$ is essentially self-adjoint (standard; source not opened).

**Way out 2 is FALSE.** With $P=k$ jumping at the zone edge, $K$ pushes states off the edge. In position space (PROVED, and NUMERICAL to four decimals):
$$[K,P]-iH=-i\,E(\pi)\,(-1)^{x-y}.$$
It doesn't fall with distance.

**It is stronger than claimed (PROVED).** Bounded $P$ also rules out Galilean boosts, $[K,P]=iM$: conjugation would shift $P$ without limit. So the obstacle isn't mainly light speed.

**Several bands:** covered. **Deformed closure**, such as $[K,P]=iH\cos k$, isn't linear in the four charges, so it needs $f_0$ to depend on matter. **Discrete time:** not covered, since there are only finite steps.

**Many particles.** Total $H$ is unbounded, so the proof needs a one-particle space that every charge preserves. A band that melts into the continuum escapes.

**Different $Q_i$?** Allowed. The proof needs only $P\approx k$ at small $k$.

## 3. Theorem 3

The circle argument is right, and zeros of $P$ do no harm. Here is an independent proof for once-differentiable $P$.

*Proof.* Fix the other momenta and let $u=k-P$, a map from the two-dimensional zone to a torus. Since $P$ is periodic, $u$ has degree one. Closure says $u$ is constant along $(P_2,-P_1)$. So $\det\partial u=0$ wherever $P\ne0$. By Sard's theorem almost every value is regular, and degree one means it is reached. It can only be reached where $P=0$, and there $u=k$. So $P=0$ almost everywhere, hence everywhere. ∎

NUMERICAL: the best relative misses found at reach 1 to 4 are 0.39, 0.22, 0.18 and 0.16. Spin and several bands stay open.

## 4. Theorem 4

[Shiraishi and Tasaki](https://arxiv.org/abs/2412.18504) (sections 2 and A.1) cover spin-½ nearest-neighbour models with $J_X,J_Y\ne0$, any $J_Z$ and any uniform field, in two or more dimensions.

- Theorem 2.1 excludes charges of width 3 to $L/2$. It doesn't assume translation invariance, and holds on the infinite lattice.
- Theorem 2.2 leaves $H$ plus one-site terms at width two. Neither is a momentum, so other strictly local densities don't help.
- Quasi-local charges are open. The authors call that "a grand challenge".

A rule using finite translations has no local density, so it escapes. That generic lattices fail this too is a CONJECTURE.

## 5. What it says about nature

It partly restates "lattices break Lorentz symmetry". What it adds is the order: the failure enters with Newton's force, and no dressing in the stated class removes it.

**It doesn't exclude emergent gravity.** With approximate closure, misses go as $(ka)^n$. The rules are then not exactly first class, so extra modes must be gapped, screened or tuned away. [Carlip](https://arxiv.org/abs/1207.2504) (section 3.5) already warns that an "approximate symmetry" can be qualitatively different from an exact one. Whether $(ka)^n$ misses stay harmless after loops wasn't computed.

| Programme | What they'd learn |
|---|---|
| [Gu–Wen](https://arxiv.org/abs/0907.1203), [Xu–Hořava](https://arxiv.org/abs/1003.0009) | Their constraints are emergent, so nothing is excluded. Their exact linear rules can't be extended to ordinary lattice matter exactly |
| Causal dynamical triangulations, Hamma-type models | Nothing direct: no exact canonical rules about flat space |
| Loop gravity | Not covered: no flat-space expansion, often finite shifts only |
| Discrete gravity (Dittrich and others) | A concrete matter-side cause for the expected non-locality |

## 6. Closest earlier work

| Source | What it has | What remains |
|---|---|---|
| [Marolf](https://arxiv.org/abs/1409.2509), theorem in section 2 | If energy is a boundary term, local kinematics freezes the bulk, lattice included | Broader than ours for emergent gravity. No closure calculation |
| [Marolf and Morrison](https://arxiv.org/abs/0810.5163), introduction | Background symmetries become gauge symmetries when space is compact | Lemma 1's root. No lattice |
| [Thacker](https://arxiv.org/abs/hep-lat/9809141), eqs 4–6 | On the eight-vertex lattice "the Poincare algebra is replaced" by an infinite tower, $[K,H_n]=H_{n+1}$ | **Must cite.** No gravity |
| [Bahr, Dittrich and He](https://arxiv.org/abs/1011.3667), section 1 | Linear symmetry survives; higher order breaks it | No matter algebra |
| [Dittrich](https://arxiv.org/abs/1201.3840), introduction | Exactly invariant actions for 4D gravity will be non-local | **Must cite.** Not derived from matter |
| [Bonzom and Dittrich](https://arxiv.org/abs/1304.5983) | Exact closure in 3D, and in flat or evenly curved 4D sectors | No conflict: no moving matter |
| [Loll](https://arxiv.org/abs/gr-qc/9708025) | Spatial rules close as spacing goes to zero | Fixed spacing |
| [Bojowald, Brahma and Reyes](https://arxiv.org/abs/1507.00329) | Modified loop models close in vacuum but fail with local matter | Closest in spirit; spherical symmetry |
| Carlip, sections 3.1 and 3.4 | Lattice Lorentz symmetry needs infinitely many neighbours (citing Dowker); emergent constraints may fail to commute | General argument, no theorem |
| [Suassuna](https://zenodo.org/records/25295497), sections 4.3 and 7 | Closure is more than propagation; matter closure "must be checked" | Asks nearly this question |
| [Salem](https://zenodo.org/records/25645091), abstract only | Exact linear rules on a cubic lattice | No non-linear theory |

That a self-adjoint boost forces unbounded energy is standard. We found no earlier explicit statement that lattice gravity's own algebra forces it on matter at order $\kappa^2$.

**Search limits.** arXiv, web and Zenodo, 29 December 2026, about 55 queries. Many arXiv phrase queries returned nothing, so absence is weak evidence. Citations weren't followed. Thacker's 1980s papers and Moncrief's originals weren't opened. So this falls short of a full search.

## Safe wording

> Take continuous-time gravity on an infinite regular lattice, with finite-range, translation-invariant rules expanded about flat space. Suppose the fields are Einstein's, matter enters first at order $\kappa$ with no field–matter mixing at that order, and the lowest structure functions don't depend on matter. Then the rules can close exactly at order $\kappa^2$ only if matter's own energy and momentum densities generate exact boosts. Finitely many bands of free particles with bounded energy can't do this. Ways round this include infinitely many bands, extra fields, other couplings or approximate closure. This doesn't exclude gravity that emerges at long wavelength. We found no earlier explicit statement; the ingredients are known.

Don't say "gravity can't live on a lattice", "whatever the dressing" or "tails rescue it".

**Who would care.** People building Hamiltonian lattice or qubit gravity, and those after exact discrete constraint algebras. Many others would say "of course".

## Verdict

**Alive as a short, sharp note. It doesn't meet the project's bar.** Chance a further round gives something specialists would use: **25/100**.

**Best next calculation.** Allow every order-$\kappa$ mixing linear in matter and ask whether it can cancel $P'(k)-1$. If not, the weakest assumption goes. Then count the extra modes, and their strong-coupling scale, when closure misses by $(ka)^2$.

**What would change our mind.** A working order-$\kappa$ mixing, or an earlier paper with the matter-side argument.
