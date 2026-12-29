# Route A: what is already published on lattice gravitons

D260 · 29 December 2026 · Claude Code agent, literature specialist for route A. No specialist has checked this.

**Short answer.** The signs D260 asks about are known. Pretko published the energy of two vector charges in 2016: like charges repel. Gu and Wen published the force between two masses in 2009: like masses attract, but only in the model they call unreliable. A preprint of 25 December 2026 has already compared frame dragging in a local lattice model with Einstein's. We found no stable local model with both signs and Einstein's strength.

Notation: $E^{ij}$ is the momentum conjugate to a symmetric field $a_{ij}$. The vector constraint is $\partial_iE^{ij}=q^j$ (momentum charge). The scalar constraint is $R^{ii}=m$ (mass charge). The trace weight $w$ appears in $\frac J2[(E^{ij})^2-w(E^{ii})^2]$. Einstein needs $w=\frac12$.

## The map

| Model | Constraint | Waves | Charges and mobility | Static force, like charges |
|---|---|---|---|---|
| Gu–Wen L-type (0907.1203) | both | $\omega\propto k^3$, robust | mass and momentum defects; mass defect static (our check) | masses **repel**, stated as $r^{-4}$ |
| Gu–Wen N-type (gr-qc/0606100, 0907.1203) | both | $\omega\propto k$, "not a reliable result" | same; mass moves only with momentum charge (our check) | masses **attract**, $m_1m_2/r^2$ |
| Xu (cond-mat/0602443, 0609595) | vector | $\omega\propto k^2$, stable | vector defects; no force given | not given |
| Xu–Hořava (1003.0009) | vector | $z=2,3$; local $z=1$ "still unavailable" | not worked out | not given |
| Rasmussen–You–Xu (1601.08235)* | several | mostly soft; a scalar-charge model has $\omega\propto k$ | qualitative | not given |
| Pretko vector charge (1604.05329, 1606.08857) | vector | $\omega\propto k^2$ | move only along their own charge vector | **repel**, $1/r$ energy |
| Pretko scalar charge (1606.08857, 1702.07613) | $\partial_i\partial_jE^{ij}=\rho$ | $\omega\propto k$, extra modes | fractons, stuck alone | **repel**, energy linear in $r$; a separate short-range attraction from dipole exchange |
| Salem, linear model (Zenodo 25645091) | both, exact | $\omega\propto k$ | one defect can't move | masses **attract**, $1/r$ |
| Salem, Model M (Zenodo 25645543) | both, exact, local | 2 tensor, 1 scalar, 2 photon-like | mass can move | masses **attract**, $1/r$ |

\* Abstract and searches of the text only. Salem's preprints are not refereed.

**Same for every row.**
- **Light.** None contains light that must share the graviton's cone. Model M's photon-like waves match only at one tuned coupling.
- **Equal coupling.** None derives it for all matter.
- **Nonlinear completion.** None has one. Xu and Hořava say their symmetries forbid self-interaction.
- **Frame dragging.** Only Salem computes it.

**Other routes**

| Route | Where it stops |
|---|---|
| Zhang–Hu 4D quantum Hall edge (cond-mat/0110572) | Linear Einstein waves, but all higher spins too, an "embarrassment of riches". Elvang and Polchinski (hep-th/0209104): interacting gravity "cannot arise in this way". |
| Volovik, $^3$He-A (gr-qc/0005091) | Fermions share an effective metric. But the Einstein term is small beside the superflow energy, and the "gravitons" are massive. |
| Levin–Wen string-nets (cond-mat/0407140, hep-th/0507118)* | Photons and Dirac fermions. The abstracts claim no graviton. |
| Diakonov, Vladimirov (1208.1254) | Metric from fermion pairs. The Einstein limit "is not automatic" and needs a phase transition. |
| Lee (1803.00556) | The chosen matter Hamiltonian is "not local in the usual sense". |
| Spin nematics (2310.10078) | Linear spin-2 Goldstone waves. No gauge constraint, so no mass charge. |
| Regge lattices (Kulkarni, Brusa; Zenodo 2026)* | Gravity's action is put in. |

## Two momentum charges

Pretko (1606.08857) uses $H=\frac12E^2+\frac12B^2$ and finds

$$\phi^j=\frac1{8\pi}\left(\frac{(p\cdot r)r^j}{r^3}+3\frac{p^j}{r}\right),\qquad V=p'_j\phi^j .$$

So parallel charges repel. Pretko does not compare this with gravity.

We redid it with Einstein's weight (symbolic algebra, KNOWN physics). Set $w=\frac12$, $E^{ii}=0$, $\partial_iE^{ij}=-\frac12P^j$ and $J=32\pi G$. The pair energy is

$$\frac{G}{2r}\left[7\,p\cdot p'+(n\cdot p)(n\cdot p')\right].$$

This equals general relativity's momentum term (Schäfer and Jaranowski, 1805.07240, 1PM appendix). Pretko's ratio is 3:1 and Einstein's is 7:1. **The sign is the same, and it comes free with a positive kinetic energy.** The sign alone proves little.

## Frame dragging

Salem (25645543) finds Model M as built gives "frame dragging of the opposite sense to general relativity". Adding a strain coupling gives the right sign. Its size is 19.6 to 38.2 mas/yr, against 39.2 for Einstein. For the model with both rules exact, Salem recovers Einstein's value, but says this "checks the response, not the source": the source $-\frac12P_i$ is put in.

**Our check: at $w=\frac12$ most of that source is forced.** From $\dot a_{ij}=J(E_{ij}-\frac12\delta_{ij}E_{kk})$,

$$\partial_tR^{ii}=-J\,\partial_jq^j .$$

This is the linearised Bianchi identity (KNOWN). It says mass can move only by carrying momentum charge. For a compact moving defect it fixes $q$ to be $-\frac12Mv$ at leading order. Spin is not fixed this way. At any other $w$ an extra $\partial^2E^{ii}$ term spoils the link. Model M has $w=0$, which fits its need for an added coupling. So "matter can't move" kills the L-type and scalar-charge models, not the N-type.

## Is there a no-go?

Partly. We found four pieces and no general theorem.

1. **Linear waves.** The term that gives $\omega\propto k$ is invariant only up to a boundary term. Xu and Hořava say it "cannot be generated … through perturbation theory". Salem argues that local, compact and exactly invariant forces $\omega\propto k^2$ or softer. One step there is assumed, not proved.
2. **Positivity.** Salem states the mechanism: when field energy is a sum of squares, "like sources repel".
3. **Penalties.** Salem shows an energy penalty can't hold the vector constraint when $w=\frac12$. The energy stays indefinite at any strength.
4. **Nonlinear gravity.** Marolf (1409.2509) argues that if gravity couples to all energy, a theory with local kinematics must have its bulk dynamics "frozen". Marolf exempts the linear theory. Barceló and others (2108.06582)* discuss its limits.

**A short general version of 2 (PROVED, for quadratic models only).** Take any translation-invariant $H=\frac12\phi^\dagger K\phi$ with $K\ge0$ and a linear constraint $C\phi=m$. The least energy is $\frac12m^\dagger\tilde K(k)m$ with $\tilde K\ge0$. So a $1/k^2$ tail is positive, and like charges repel at long range. Attraction needs $K$ negative somewhere off the constraint surface. In the N-type that is the conformal mode, giving $-gm^2/4k^2$ per mode.

**Point 3 bites the published N-type model.** We put a number on it (exact arithmetic, plus a $4^3$ search; not refereed). In Gu and Wen's lattice Hamiltonian, set $\phi^{aa}(i)=(-1)^i\pi/6$ for all three $a$, and everything else to zero. Their continuum fields carry that same $(-1)^i$, so this is a *uniform* trace.
- Both constraint penalties vanish exactly.
- The energy is $\left(\frac52-\frac{3\sqrt3}2\right)n_G\tilde J\approx-0.098\,n_G\tilde J$ per site, below the assumed vacuum.
- At that point the effective trace weight is $\cos(\pi/2)/2=0$, not $\frac12$.

So at large $n_G$, where the spin-wave argument is meant to hold, gravitons are expanded around a state that is not the ground state. Gu and Wen themselves ask for more reliable methods.

## Input and derived

| | Status in the best published model |
|---|---|
| Two constraints, $w=\frac12$, linear waves | INPUT |
| Mass attraction, $1/r$, two helicities | DERIVED from those |
| Momentum repulsion, 7:1 | DERIVED |
| $-\frac12P$ for a moving mass | DERIVED only if $w=\frac12$ and constraints are exact |
| Defect energy equals its mass charge; light's coupling and speed | INPUT |
| Same field for different insides | not shown for composite matter |
| Nonlinear closure, tiny vacuum energy | missing |

## What is open

1. Is there a local, compact Hamiltonian, bounded below, with an *exact* vector constraint, $w=\frac12$ and $\omega\propto k$? Salem's argument says not with one tensor field. Auxiliary fields are the gap: Model M uses one, but at $w=0$.
2. Can a defect's energy be forced to equal its mass charge?
3. Can light be forced onto the same cone?
4. Does any of it survive nonlinear coupling, given Marolf?

## Search record

Searched to 29 December 2026: arXiv abstracts; INSPIRE papers citing Gu–Wen, Xu, Xu–Hořava and Pretko 1702.07613; Zenodo titles; the web. We found no earlier comparison of Pretko's vector-charge energy with Einstein's, and no numerical study of the N-type phase. Starred items were read as abstracts, or abstracts plus text searches. We did not open Weinberg–Witten or Volovik's later tetrad papers. We could not reproduce the L-type $r^{-4}$ force: our isotropic continuum check gives only a contact force. Lattice anisotropy may explain that. No scripts were saved; the formulas above are enough to redo each check.

## Verdict

**Known**, as D260 was posed: its third kill ("someone has already computed the sign") applies. A narrow part is **alive**: question 1.

**Chance a further round gives something specialists would use: 12 in 100.** The likeliest win is a no-go.

**Best next calculation.** Take one tensor field plus any finite set of auxiliary compact fields with Gauss laws. Ask whether an exact vector constraint, $w=\frac12$ and a Hamiltonian bounded below can coexist. Start with Model M's quadratic part and try to raise $w$ from 0.

**What would change our mind.** Up: one explicit local bounded example at $w=\frac12$, or a simulation showing an N-type phase. Down: a proof that auxiliary fields don't help, or that Marolf's freezing already applies once defects carry their own energy.
