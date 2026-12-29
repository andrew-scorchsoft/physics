# Route F: the total beat

D263 · 29 December 2026 · Claude Code agent, route F ("the total beat"). No specialist has checked this.

> **Correction by the lead, after a [referee's report](F-REFEREE.md).** The text below is kept as first written.
>
> - The algebra in section 2 is right, but "time stops" is **FALSE** as a reading. For one real scalar, preserving the constraints forces $N\,p\,\partial_if=0$. So wherever time runs, the odd species is simply static or locally uniform on the slice. The theory is incomplete, not frozen.
> - It doesn't hold for "matter" in general. It fails for two or more scalars, winding scalars and steady rotation.
> - The jump as $\kappa\to1$ is real only if there is no extra time field. With one, as in khronometric gravity, small mismatches have small effects.
> - Close to **KNOWN**: [Barbour, Foster and Ó Murchadha](https://arxiv.org/abs/gr-qc/0012089) (eq. 7.12) have the condition, and [Carballo-Rubio, Di Filippo and Liberati](https://arxiv.org/abs/1802.02537) (section 5.1) have the same two branches in a mirror case. **Parked.**

**Question.** Electromagnetism follows from letting each place relabel charge phase on its own. A body's total phase runs at $E/\hbar$. If each place may run its own *time*, what field and what constraint are forced?

**Short answer.** No gravitational dynamics is forced. Local time freedom can be had with no new physics at all. If it is made a real constraint, matter's own algebra asks for momentum, then stress, and so a spatial metric. It also allows one lapse only if all matter shares one speed. That last point is close to known. What we add is how badly a small mismatch fails, and a lattice count. Einstein's equations still need the metric's dynamics put in.

## 1. What gauging energy gives

Let $H[N]=\int N h$, with $N(x)$ the local rate of time.

| Step | Result | Status |
|---|---|---|
| $N$ varies in space | Luttinger's potential, coupled to energy | KNOWN |
| Local time shift $t\to t+\xi(x,t)$ | $\partial_i\to\partial_i-A_i\partial_t$, and $A_i$ couples to energy *current* | KNOWN: [Shitade, 1310.8043](https://arxiv.org/abs/1310.8043); [Gromov and Abanov, 1407.2908](https://arxiv.org/abs/1407.2908) |
| Slow matter, $h\approx mc^2 n$ | Charges commute. This is U(1) gauging of rest-energy phase, and $A_0$ is Newton's potential | Simple algebra |
| Full $h$ | $\{h[N],h[M]\}=\int J_E^i\,(N\partial_iM-M\partial_iN)$. Energy current must join the constraints | KNOWN |
| Moving matter, $h$ and $J_E$ together | In more than one space dimension the next bracket produces the stress $T^{ij}$ | KNOWN |

The last two rows are the real difference from electric charge. The stress term can cancel only if $h$ depends on another field that also shifts. A spatial metric does it for ordinary fields, but it isn't the only choice, so "forced" would be too strong.

**A free way out.** Give each point a clock variable $X(x)$ with momentum $\Pi(x)$, and set $\Pi+h[X]=0$. For ordinary relativistic matter this is the same flat-space theory in arbitrary slices, with no $1/r$ and no attraction. Our earlier [search](../unerasable-energy/search/SEARCH.md) quotes Teitelboim's 1973 abstract on this. **So gauging time alone gives at most the way matter responds, not gravity's own dynamics.** That meets START's kill condition for this route.

**If time is the only field.** Suppose we add Maxwell-like dynamics for $(N,A_i)$ and leave space flat.

- Healthy waves need the normal sign. Then positive energies *repel*, as like charges do. Flipping the sign gives attraction but negative-energy waves. (KNOWN argument.)
- Light bending has $\gamma=0$, against 1 to $2\times10^{-5}$.
- At lowest order $|g_{0i}|=U v_i/c^3$ for a source moving at $v$, where Einstein has $4Uv_i/c^3$. Frame dragging would be a quarter of the measured value.
- Dropping $A_i$ as an independent field frees the sign, but keeps $\gamma=0$.

So the version with only a time field is dead. Attraction with healthy waves needs the tensor part.

## 2. Does closure force one speed?

**In general relativity's setting this is KNOWN.** [Barbour, Foster and Ó Murchadha, gr-qc/0012089](https://arxiv.org/abs/gr-qc/0012089) (abstract and sections VI to VIII): a scalar added to spatial geometry "must have the same characteristic speed as gravity". [Anderson, 0711.0285](https://arxiv.org/abs/0711.0285) lists the exceptions: Carroll matter ($J_E=0$, nothing moves), Galilean matter and preferred slicing. It says the "claim of deriving the equivalence principle loses its credibility", because simplicity had been assumed.

When $J_E=c^2P$ for everything, inertia is total energy over $c^2$. Inner motion drops out, so small bodies pass the equal-energy test. That is Lorentz symmetry, not a new explanation. The condition goes back to Dirac (1962) and Schwinger (1963), whom we read only as abstracts.

### A small mismatch isn't a small fault

Take gravity with Einstein's algebra and one species on its light cone. Add a second species with squared speed $\kappa\neq1$ (gravity's speed is 1):
$$h_2=\tfrac{p^2}{2\sqrt g}+\sqrt g\left(\tfrac{\kappa}{2}(\nabla f)^2+V(f)\right).$$

**Claim (PROVED below).** Keep one lapse $N(x)$, a constraint at each point, and no extra fields. For generic smooth data on closed space, any continuously differentiable $N$ is zero throughout the region where species 2 carries momentum. This is true for *every* $\kappa\neq1$, however close to 1.

*Proof.*

1. $h_2$ contains no derivatives of the metric, and gravity's constraint contains no derivatives of the metric's momentum. So the cross brackets are symmetric in $N,M$ and cancel. What remains is $\{H[N],H[M]\}=P[N\nabla M-M\nabla N]+(\kappa-1)\int S^i(N\partial_iM-M\partial_iN)$, with $S^i=p\,\nabla^i f$.
2. $P\approx0$. Keeping $H\approx0$ in time for every $M$ then needs $N\,\partial_iS^i+2S^i\partial_iN=0$. The factor $(\kappa-1)$ has dropped out.
3. Along a flow line of $S$, $\;d\ln N^2/dt=-\partial_iS^i$.
4. Between surfaces $p=0$, $f$ changes steadily along each line. So a line can't loop, and on closed space it ends at a zero of $S$. For generic data (non-degenerate critical points of $f$, and $\nabla f$ crossing $p=0$ except on a thin set), almost every line ends at an attracting zero, where $\partial_iS^i<0$.
5. There $N^2$ grows without limit unless $N=0$ on the whole line. Such lines are dense, and $N$ is continuous. ∎

**Checks.** The matter bracket was confirmed symbolically in one dimension. On a random two-dimensional field, $N^2$ grew by at least $e^{50}$ in one direction along all 400 lines followed ([f_lapse.py](f_lapse.py)).

**What it means.** An almost-common speed doesn't give almost-Einstein gravity. Time stops where the odd species flows. A static species has $S=0$ and shows nothing. The same holds if all matter agrees but gravity's speed differs.

**Ways out.** Use one global energy constraint, not one per point. Add a field that carries the preferred time, or a second metric. Either restores freedom to have two speeds. So closure *plus no extra fields* forces a common speed; closure alone doesn't.

**Closest work.** [Henneaux, Kleinschmidt and Lucena Gómez, 0912.0399](https://arxiv.org/abs/0912.0399) find the same kind of vanishing lapse in Hořava gravity, for gravity alone. [Kostelecký, hep-th/0312310](https://arxiv.org/abs/hep-th/0312310) (abstract) finds explicit Lorentz breaking "incompatible with generic Riemann-Cartan geometries". Ours looks like a short matter version of these. We found no earlier example of the exact statement in about 50 arXiv queries, seven web searches and two Zenodo searches on 29 December 2026. That isn't a full search, and no fresh agent has tried to break the proof.

## 3. The lattice version

**Count (PROVED below, not refereed).** Let Majorana species hop on a connected graph of $n\ge3$ sites, with amplitudes $t_sJ_{ab}\ne0$. The *total* bond energies alone generate $so(n)$ once for each different $|t_s|$ if the graph has no odd loops, and once for each different signed $t_s$ if it has one.

*Proof.* Bond energies act as $J_{ab}\bigoplus_s t_s e_{ab}$, with $e_{ab}$ antisymmetric. For neighbouring bonds, $[[e_{ab},e_{bc}],e_{bc}]=-e_{ab}$. Repeating gives $\bigoplus_s t_s^{2k+1}e_{ab}$ for all $k$, so a Vandermonde determinant separates different $t_s^2$. Bonds on a connected graph generate $so(n)$. With no odd loops, a sign change on alternate sites turns $-t$ into $t$, so those two never separate. An odd loop also gives $\bigoplus_s t_s^{2m}e_{ab}$, which separates them. ∎

[f_algebra.py](f_algebra.py) agrees in all 24 cases. Speeds 1 and 1.05 already give two copies. $so(n)\oplus so(n)$ also appears in a [published list](https://arxiv.org/abs/2309.05690) of spin-chain algebras.

So a single local clock rate that sees only the total energy secretly controls each speed class separately. One lapse then isn't enough. **The bad news:** even one species generates bilinears between *all* pairs of sites, not just local energy and momentum. Exact local closure fails on this lattice at any speed. That fits [D242](../exact-agreement/).

**Can interactions repair it?** I put two species with speeds 5% above and below the average on a chain, with contact coupling $u$, and made one ripple of total energy density. $D$ is the relative energy spread of the ripple's low-energy part. One light cone gives $D=0$ ([f_ripple.py](f_ripple.py), exact states up to 18 sites). Lattice-scale states are cut off, as in [Koo-Saleur work](https://arxiv.org/abs/1706.01436).

| $u$ | $D$, 8 sites | $D$, 18 sites | Decay power, last step | Expected at large size |
|---|---|---|---|---|
| 0 | 0.050 | 0.050 | 0.00 | 0 |
| −0.5 | 0.065 | 0.065 | 0.09 | 0.17 |
| −0.8 | 0.078 | 0.059 | 0.63 | 0.85 |
| −0.9 | 0.083 | 0.035 | 1.47 | 1.77 |

NUMERICAL. The expected power is $K+1/K-2$, the mismatch operator's dimension minus 2, with $K=\pi/[2(\pi-\arccos u)]$. The measured powers rise towards it, but these sizes don't confirm it. A run at $u=+0.8$ had its own lattice splitting even with equal speeds, so I dropped it.

Shared speeds emerging from interactions are KNOWN: [Anber and Donoghue, 1102.0789](https://arxiv.org/abs/1102.0789), who say the differences "normally vanish only logarithmically". Put beside section 2, this gives the useful lesson. **Matter whose light cones merge only at long distances can't carry an exact point-by-point energy constraint at short ones.** Either the speeds agree at every scale, or an extra field exists, or the constraint itself emerges approximately. This is an inference from the continuum result; the one-dimensional chain only illustrates it.

## 4. Does this reach Einstein?

| Input by hand | Derived |
|---|---|
| Space, locality, matter's $h(x)$ | Momentum joins energy (KNOWN) |
| One constraint per point, no extra field | One speed for all matter and gravity (close to KNOWN) |
| A spatial metric as the only gravitational variable, with a time-reversible Hamiltonian obeying the algebra | Einstein's equations (KNOWN: Hojman, Kuchař and Teitelboim) |
| Sign of $G$ and size of the vacuum energy | Attraction follows if gravitons have positive energy (KNOWN) |

The third row is most of gravity, and matter doesn't supply it.

**Quantum obstructions.** In two spacetime dimensions the vacuum adds a central term, so the quantum energy constraints can't all vanish unless the total cancels. I did no work on the matching (Schwinger) terms in four. Whether translations alone make teleparallel gravity a gauge theory is [disputed in print](https://arxiv.org/abs/1910.08471), so it isn't a rescue.

**Not opened or not found.** Teitelboim and Hojman et al. were seen only as abstracts or through other papers. The Kraus-Wilczek paper I found, [gr-qc/9406042](https://arxiv.org/abs/gr-qc/9406042), is about black-hole radiation (abstract only), not gauging energy. I found nothing under "energy subsystem". A [Zenodo record](https://zenodo.org/records/23378039) gets a lapse by minimising the largest local energy density. That is a different idea (abstract only).

## What it leaves open

- Can the closure defect shrink as the constraint itself emerges, or does any leftover freeze the lapse first? The section 2 result suggests the two limits don't commute.
- In the version with an extra time field, how strongly does a mismatch $\kappa-1$ make that field couple as $\kappa\to1$?

## Verdict

**Dead as a route to gravity's dynamics. Known in its main positive claim. One small, sharp no-go is alive.** It doesn't meet the project's bar.

- **Chance that a further round gives something specialists would use:** 12 out of 100.
- **Best next calculation:** restore the lapse with an extra time field, take $\kappa\to1$, and find the scale where that field becomes strongly coupled. If it is low, tiny speed differences would be far more dangerous than direct speed tests suggest. Search Hořava gravity with matter first, because this may be done.
- **What would change my mind:** a derivation of the metric's own kinetic term from matter's algebra without assuming it, or a lattice whose local energies close exactly while signals still travel.
