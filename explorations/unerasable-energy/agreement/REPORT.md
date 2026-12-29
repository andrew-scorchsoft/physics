# Agreement between observers who slice history differently

29 December 2026, Claude (Opus 5.6), working blind to the parent question. Nobody else has checked the proofs here. No physicist has.

> **Corrected after a [referee's report](../../exact-agreement/referee/REPORT.md), 29 December 2026.** The lattice theorem holds only on a fixed graph, for normalised advances, with clocks that tick, and when records are compared at the same nearby clock readings. **The "best single statement" in the verdict below leaves those out and is FALSE as written.** Two exits were missing: a graph that is itself part of the state, and stopped clocks. There is also no robust version when the allowed slices are restricted. Smolin argued the core point for one loop quantum gravity constraint in 1996 ([gr-qc/9609034](https://arxiv.org/abs/gr-qc/9609034)).

**Bar met? No.** The headline hoped for, "agreement whatever the order forces general relativity", is **KNOWN**. What survives is a short no-go about lattices, and two exact sensitivity formulas inside one family of theories.

## The answers in brief

1. Fixed causal graph: agreement is just commuting gates. **KNOWN**, shallow.
2. If records set the geometry, two advances need only commute up to a relabelling. The size of that relabelling is the inverse metric, so it depends on the state.
3. In the continuum, demanding this of a spatial metric with a constraint quadratic in momenta gives general relativity. **KNOWN** (Gomes and Shyam 2016, put in exactly these terms by Gomes and Butterfield 2020).
4. On a lattice: **PROVED** below. If site-by-site advances agree exactly, have finite range and vary analytically, and each site carries its own clock, no signal ever gets more than twice that range. So exact agreement needs the continuum, or fixed-size steps, or long-range rules, or no signals.
5. Robust version: **PROVED** formulas in a family with one free number and one free function. No bound for general theories.

## 1. Fixed causal graph

**PROVED / KNOWN.** Let a finite partial order of events act on a state space $S$, event $e$ by a map $A_e$. If $A_eA_f=A_fA_e$ for every unordered pair, every compatible order gives the same final state, because any two compatible orders differ by swaps of adjacent unordered events. Conversely, if all orders agree at every intermediate slice, then $A_eA_f=A_fA_e$ on every state reachable just before both. It holds for any set and any maps. It contains no geometry, no speed and no gravity.

If the state decides which updates are allowed, this becomes confluence of a rewriting system. [Gorard](https://arxiv.org/abs/2004.14810) calls the matching property causal invariance and equates it with discrete general covariance. Confluence is weaker than closing the deformation algebra below, and doesn't by itself select Einstein's equations.

## 2. When the records set the geometry

Let $X_x$ be the state-dependent flow "advance here", with finite range $r$, and $Y_x$ the flow "relabel here". Agreement now means

$$[X_x,X_y]=\sum_z c^z_{xy}(\text{state})\,Y_z\quad\text{on the states that satisfy the constraints,}$$

and the constraints must be preserved. The coefficients may depend on the state, because the second advance is along a normal that the first has tilted.

**Where the inverse metric comes from (KNOWN, checked here).** Advancing by $N$ tilts the unit normal by $-q^{ij}\partial_jN\,e_i$. So the two orders differ by a slide $q^{ij}(N\partial_jM-M\partial_jN)$. For a polygon of events in flat 1+1 spacetime, moved along its own discrete normals, `geometry.py` finds the commutator is tangential to 7 parts in $10^9$, with coefficient $1/\text{length}^2$ to order 1.97 in spacing. A drawn-out derivation is in [Bojowald and Paily](https://arxiv.org/abs/1112.1899), section 2.

**What gives the algebra without assuming a spacetime?** The slide must be antisymmetric in $N,M$. Assume also (a) finite range, keeping the fewest derivatives, (b) covariance under spatial relabelling, (c) the metric is the only tensor available, and (d) no momentum dependence. Then it is $\sigma q^{ij}(N\partial_jM-M\partial_jN)$ with a constant $\sigma$. Agreement alone doesn't fix $\sigma$:

* $\sigma>0$: Lorentzian, $\sqrt\sigma$ is the signal speed.
* $\sigma=0$: neighbours never influence each other (ultralocal or Carroll limit).
* $\sigma<0$: Euclidean.
* If (d) goes, $\sigma$ becomes a function $\beta$ of the state, as in deformed algebras. It can even change sign.

In 1+1 dimensions the state dependence can be removed by rescaling the lapse, giving a true Lie algebra. So 1+1 is a weak test of the part that matters.

## 3. The continuum theorem

**Source access.** Hojman, Kuchař and Teitelboim, *Annals of Physics* 96 (1976) 88, is closed access and I couldn't open the full text. I read [its abstract](https://www.osti.gov/biblio/7194714): general relativity is "the only (time-reversible) canonical representation" of the hypersurface deformation generators "if the intrinsic metric of that hypersurface and a conjugate momentum are the sole canonical variables". The assumption list below is from section 2 of [Gomes and Butterfield](https://arxiv.org/abs/2010.16199), who restate the theorem. Check it against the original before relying on it.

**The closest prior result has the headline.** Gomes and Butterfield ask that a final state be "independent of the order in which two different changes are successively applied", up to spatial relabelling, without assuming a spacetime. Their Corollary 2 says the only theory of the assumed form that does this is general relativity. The proof is in [Gomes and Shyam](https://arxiv.org/abs/1608.08236), who allow any local kinetic term quadratic in the momenta. [Khoury, Miller and Tolley](https://arxiv.org/abs/1305.0822) argue similarly from spatial covariance and two graviton modes, calling theirs "evidence". [Barbour, Foster and Ó Murchadha](https://arxiv.org/abs/gr-qc/0012089) got there from consistency of a square-root action.

| Assumption | Needed? What happens without it | Operational replacement? |
|---|---|---|
| Metric and momentum are the only variables | Yes. Add a scalar and scalar-tensor theories close the same algebra. Covariant $f(R)$ is one of these. | Partly. "Every record is a length comparison." That no other record exists can't be shown from inside. |
| Brackets equal the full deformation algebra | No. Closure up to an unspecified relabelling is enough for quadratic constraints (Gomes and Shyam). | Yes. This is agreement. |
| Embedded in a Lorentzian spacetime | Not as an input. The sign of $\sigma$ still has to be chosen. | Yes for $\sigma\neq0$: a neighbour can be signalled. Lorentzian or Euclidean needs well-posed prediction, a further assumption. |
| Relabelling generated by $-2\nabla_j\pi^{ij}$ | Yes. It says records carry no preferred labels. | Yes. |
| No derivatives of momentum in the constraint | No, for quadratic constraints (Gomes and Shyam). | Not needed. |
| Quadratic in momentum | Something is needed. [Mukohyama and Noui](https://arxiv.org/abs/1905.02000) build $f(\mathcal H)$ theories, and [Carballo-Rubio, Di Filippo and Liberati](https://arxiv.org/abs/1802.02537) find many such theories pass every vacuum test of equivalence to general relativity they tried. [Deformed algebras](https://arxiv.org/abs/1112.1899) give more, in reduced or effective settings. | No. I know of no reading, writing or comparing rule that gives it. |
| Time reversal | Removes a term linear in the momentum, which a canonical transformation can absorb in the quadratic case. | Yes, as a test on records. |
| Local, with a non-zero potential containing derivatives | Yes. Without the potential any kinetic coefficient closes (Gomes and Butterfield, footnote 27). | Yes: some signal gets to a neighbour. |
| All slicings allowed | Yes. [Hořava gravity](https://arxiv.org/abs/0901.3775), [cuscuton](https://arxiv.org/abs/hep-th/0609150) and [spatially covariant theories](https://arxiv.org/abs/1406.0822) keep a preferred slicing. | Yes. This is agreement, and it's the assumption that does the work. |

So locality, relabelling, signalling and agreement can be put in terms of records. "Only a metric" and "quadratic in momentum" can't, as far as I can see.

## 4. Lattices

### A no-go for exact agreement

**Set-up.** Sites on a graph, each with finitely many real records. $B_s(k)$ is the ball of radius $s$. Each advance $X_x$ changes records only in $B_r(x)$ and depends only on records there. The same goes for relabellings. Each site owns a clock $T_x$, and rods if there are relabellings, which its own advance and relabelling change and no other site's do. (Matter clocks do this: see [Brown and Kuchař's dust](https://arxiv.org/abs/gr-qc/9409001), whose energy densities "strongly commute" in the continuum.)

**Lemma (from agreement up to relabelling to strict commuting). PROVED.** Collect advances and relabellings as $Z_\alpha$, clocks and rods as $\Phi^\beta$. The matrix $W_\alpha{}^\beta=Z_\alpha\Phi^\beta$ is block diagonal by site. Where it's invertible, $\hat Z=W^{-1}Z$ still has range $r$ and $\hat Z_\alpha\Phi^\beta=\delta_\alpha^\beta$. If the $Z$ close on the constraint surface, $[\hat Z_\alpha,\hat Z_\beta]=c^\gamma\hat Z_\gamma$. Apply both sides to $\Phi^\gamma$: the left side vanishes, so $c^\gamma=0$. ∎

**Theorem 1 (no signals). PROVED.** Suppose the normalised advances $\hat X_x$ commute on the constraint surface and are real-analytic on an open domain, such as the spacelike slices. Advance everything together along $\hat X=\sum_x n_x\hat X_x$ with fixed rates $n_x$. If two allowed initial states agree on $B_{2r}(k)$, the records at $k$ stay equal for as long as both evolutions last.

*Proof.* Split $\hat X=X_{\rm near}+X_{\rm far}$, near meaning sites within $r$ of $k$. For any record $g$ at $k$, $X_{\rm far}g=0$. As the two parts commute, induction gives $\hat X^ng=X_{\rm near}^ng$ for every $n$, which depends only on records in $B_{2r}(k)$. So every time derivative of $g$ agrees at the start. Solutions of an analytic ordinary differential equation are analytic in time, so $g$ agrees throughout. ∎

If each advance can run for any length on its own, analyticity isn't needed: run the near flows first, and the far ones then leave $k$ alone.

**The exits, each checked against an example**

* *Drop analyticity.* **PROVED** by example: put a brickwork circuit into smooth pulses, so odd and even bonds switch on in separate clock windows, and only allow slices whose neighbouring clocks differ by less than the gap between windows. All advances then commute exactly and signals travel. This is section 1 in disguise. A preferred rhythm has been built in.
* *Fixed-size steps.* Constant-curvature geometry has an exact update $Y_{i,j}Y_{i+1,j+1}=(1+Y_{i+1,j})(1+Y_{i,j+1})$, where $Y$ is a cross-ratio giving each cell's size. `geometry.py` confirms it in rational arithmetic on 784 irregular cells. The algebra is a two-line identity. This is a form of the known discrete Liouville equation; I haven't traced the original source. The size of each step depends on the state, but the causal graph is fixed.
* *No signals.* Topological cases close exactly: [Bonzom and Dittrich](https://arxiv.org/abs/1304.5983), for 3D gravity and the flat and homogeneously curved sectors of 4D.
* *Infinite range.* Sample a band-limited free field at $n$ movable points. All advances agree, because they read one solution, but each depends on every record.
* *The continuum.* A region has infinitely many records and smooth solutions needn't be analytic in time, so the proof stops.
* *Linearised gravity.* [Dittrich and Höhn](https://arxiv.org/abs/0912.1817) and [Höhn](https://arxiv.org/abs/1411.5672) have exact, local, commuting constraints and lattice gravitons. This isn't a contradiction. Those constraints shift the vertices and leave the gravitons alone, which evolve only in discrete moves. At the next order Dittrich and Höhn find the symmetry breaks.
* *Clocks affected by neighbours.* If $W$ is only banded, its inverse has tails and the lemma fails. **This is the weakest hypothesis**, since in pure gravity a clock would have to be built from curvature.

**What is known.** That a perfect lattice action with signals should be non-local is an established expectation. [Bahr, Dittrich and He](https://arxiv.org/abs/1011.3667): "If the theories are not topological, the coarse grained actions will in general be non–local." [Dittrich, Kamiński and Steinhaus](https://arxiv.org/abs/1404.5288) say it "seems to be at odds with interacting theories" and prove a related result about path-integral measures. Commuting local terms not spreading signals is also standard. On 29 December 2026 I searched arXiv and the web for lattice deformation algebras, many-fingered time on a lattice, Tomonaga–Schwinger on a lattice, perfect actions and commuting local flows. I found no earlier statement of Theorem 1, but it's short enough that specialists may regard it as folklore. Zenodo and GitHub weren't searched. One 2026 paper I couldn't open, [Chrono-Grid Dynamics](https://link.springer.com/article/10.1140/epjc/s10052-026-16018-y), is described in search results as closing a lattice constraint algebra. Check it against Theorem 1 before relying on either.

**Who could use it.** [Wieland](https://arxiv.org/abs/2305.01803) has a closed constraint algebra on one tetrahedron and names many tetrahedra as "the main open problem". Theorem 1 says a version with exact closure, finite range, site-owned clocks and analytic flows would carry no signals. So look among the exits.

### How much disagreement signals cost

**Theorem 2. PROVED, for bounded quantum generators.** Let $U(T)$ evolve with local generators $h_x(T)$ and curvature $F_{xy}=\partial_xh_y-\partial_yh_x+i[h_x,h_y]$. Let $\Phi$ be the largest norm of $\sum F_{xy}$ over near $x$ and far $y$, on the triangle of slices between "all together" and "near first, then far". For $A$ at $k$ and $B$ outside $B_{2r}(k)$,

$$\Phi\ \ge\ \frac{\|[A(t),B]\|}{2t^2\,\|A\|\,\|B\|}.$$

*Proof.* The two routes differ in norm by at most $\Phi t^2/2$ (area times curvature). On the second route the far steps leave $A$ alone, so its image stays in $B_{2r}(k)$ and commutes with $B$. Hence $\|[A(t),B]\|\le2\|B\|\cdot2\|A\|\cdot\Phi t^2/2$. ∎ The triangle must lie inside the allowed slices.

`bound.py` checks this on seven spins: at $t=0.4$ the influence is 0.42 against a ceiling of 0.89, so the disagreement must be at least 1.31. It is 2.77.

### Explicit models, two methods each

**Scalar field with a $\phi^4$ term on a movable slice** (`field.py`). Flat 1+1 spacetime, clock records $T_i$ in the state, and speed set by $1-T'^2$. Continuum disagreement is zero. Method A is the commutator of the flows. Method B makes finite advances in both orders and subtracts.

| Range $r$ | A at 256 sites | order | B at 256 sites | order |
|---|---|---|---|---|
| 1 | 2.8e-4 | 1.99 | 6.1e-5 | 1.99 |
| 2 | 1.0e-6 | 3.99 | 2.0e-7 | 3.99 |
| 3 | 4.5e-9 | 5.98 | 8.7e-10 | 5.95 |

**NUMERICAL.** So disagreement falls as $a^{2r}$ for smooth states. For states that vary from site to site it doesn't fall: $a^2\|[X_N,X_M]\phi\|/\|\phi\|$ stays between 0.6 and 1.4 for all three ranges. The geometry here is fixed and only the slice moves.

**Dilaton gravity with matter that bends the geometry** (`dilaton.py`). Metric $e^{2\rho}$, dilaton, and a field whose mass depends on the dilaton. Method A is the bracket minus the expected slide. Method B starts from a state obeying every lattice constraint, advances it, and measures the violation.

| Sites | A | B | Rank of constraint brackets |
|---|---|---|---|
| 16 | 3.063e-3 | −3.065e-3 | 32 of 32 |
| 32 | 8.120e-4 | −8.121e-4 | 64 of 64 |
| 64 | 2.060e-4 | −2.060e-4 | 128 of 128 |
| 96 | 9.182e-5 | −9.182e-5 | 192 of 192 |

**NUMERICAL.** Order 1.99 by both. Full rank means that at the tested states no non-zero lapse or shift preserves the constraints exactly. Exact agreement holds for no advance at all there, though smooth states come close. [Henneaux, Kleinschmidt and Lucena Gómez](https://arxiv.org/abs/0912.0399) found the same disease in Hořava gravity: "the lapse must vanish".

**Higher dimensions.** I read these but computed nothing. Tent moves at non-adjacent vertices commute trivially, and [Barrett and others](https://arxiv.org/abs/gr-qc/9411008) use this to update in parallel. Adjacent moves are the issue. [Bahr and Dittrich](https://arxiv.org/abs/0905.1670) find the symmetry broken for curved Regge solutions, with an example indicating growth as curvature squared, and constraints replaced by "pseudo constraints". [Dittrich and Höhn](https://arxiv.org/abs/1108.1974) keep a consistent evolution without full symmetry. [Gambini and Pullin](https://arxiv.org/abs/gr-qc/0206055) let the lattice fix the lapse, which avoids the algebra by giving up free slicing.

## 5. If agreement holds only approximately

Take the constraint $H=\frac{\kappa}{\sqrt q}(\pi^{ij}\pi_{ij}-\mu\pi^2)-\sqrt q\,f(R)$ in three space dimensions, for any smooth $f$. General relativity is $\mu=\tfrac12$ with $f$ linear. With $w_i=N\partial_iM-M\partial_iN$ and $F=f'(R)$, direct variation gives

$$\{H[N],H[M]\}=2\kappa\!\int\! w_i\Big[-F\nabla_j\pi^{ij}+\pi^{ij}\nabla_jF+(1-2\mu)(F\nabla^i\pi-\pi\nabla^iF)\Big].$$

The first term is the allowed slide and the rest is disagreement. **PROVED**, and `rigidity.py` matches it to 14 digits on random six-component metrics depending on one coordinate.

**The kinetic coefficient. PROVED.** Start from empty flat space with $f(0)=0$. Two observers advance by $sN$ and $sM$ in opposite orders. The spatial curvature they record, compared after any relabelling, differs by

$$|\Delta R|=4s^2\kappa|F(0)|\,|1-2\mu|\,\big|\nabla^2\nabla^i(N\partial_iM-M\partial_iN)\big|+O(s^3).$$

So if they agree to $\varepsilon$ at order $s^2$, then $|1-2\mu|\le\varepsilon\big/\big(4\kappa|F(0)|\max|\nabla^2\nabla\!\cdot w|\big)$. In Hořava's notation $1-2\mu=(\lambda-1)/(3\lambda-1)$. Finite advances confirm it: for $\lambda=1.1$ the measured maximum is 1.5107 against 1.5098, closing as $s^2$. For $\lambda=1$ it is zero to $10^{-13}$.

**The potential. PROVED, locally.** Use metrics $dx^2+A(x)^2(dy^2+dz^2)$ with trace-free momentum $\pi^i{}_i/\sqrt q=(2u,-u,-u)$. The constraints become $u\propto A^{-3}$ and $f(R)=6\kappa u^2$, a second-order equation for $A$ that can be solved near any point if $F\ne0$, with $u$ and $u'$ free there. The disagreement density is then $8\kappa f(R)\,u'F'(R)/F(R)$. So if it never exceeds $\varepsilon$ on such patches,

$$\left|\frac{f''(R)}{f'(R)}\right|\le\frac{\varepsilon}{8\kappa\,|u'|\,f(R)}\qquad\text{wherever } f(R)>0,$$

and $f$ is close to linear, whatever $\mu$ is.

**Limits of these bounds**

* They fail as $F\to0$. Without signals there is nothing to disagree about.
* They bound the free-slicing rule, not every prediction. With a preferred slicing and an extra constraint, the $\lambda$ model is equivalent to general relativity ([Bellorín and Restuccia](https://arxiv.org/abs/1004.0055), asymptotically flat; [Loll and Pires](https://arxiv.org/abs/1407.1259) treat closed space). So this is no experimental limit on $\lambda$.
* They say nothing about extra fields, other potentials, or constraints that aren't quadratic. A robust Gomes–Shyam theorem is open. I found no earlier one.
* Homogeneous models can't help: if $N$ and $M$ are constant, $w=0$ and agreement is automatic.

## Verdict

**Best single statement (FALSE as written, see the note at the top).** If site-by-site advances on a lattice agree exactly in any order, up to relabelling, with finite range, analytic flows, finitely many records per site and a clock owned by each site, then no signal ever travels more than twice the range.

**Hypotheses.** Those six. Dropping analyticity, finite range, finite records or continuous advance each opens a known exit.

**Weakest step.** Site-owned clocks. They're natural with matter and unproved for pure gravity. Second weakest is novelty: the proof is a few lines and the moral was already expected.

**Is it circular?** Theorem 1 isn't: it assumes no metric, light cone or field equation. Getting general relativity from agreement is partly circular. The spatial metric, its conjugate momentum and the quadratic form all go in by hand, and those choices do much of the selecting.

**What it rules out.** An exactly slicing-independent lattice gravity with local, analytic, continuously adjustable advances, matter clocks and travelling signals. It leaves discrete-step, quasi-local and continuum versions alive. "Agreement of records" as a new derivation of Einstein's equations is also ruled out as a claim, since it's published.

**What it leaves open**

* Does Theorem 1 survive when clocks are curvature scalars that neighbours affect? A counterexample would show how to build local lattice gravity.
* For fixed spacing, how fast can the worst disagreement fall as the range grows, while signals still travel? Theorem 2 gives a floor. The test above didn't fall at all for rough states up to $r=3$.
* Is there a bound like section 5's for every constraint quadratic in momentum?

**Observable consequence.** None claimed. The curvature mismatch is a thought experiment.

## Running it

Needs `numpy`. `geometry.py`, `field.py`, `bound.py` and `dilaton.py` take under a second each, and `rigidity.py` about 55 seconds.
