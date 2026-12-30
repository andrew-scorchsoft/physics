# Referee: can momentum be the charge of an exact Gauss law on a lattice?

D260 · 29 December 2026 · Claude Code agent, hostile referee, then extender. No specialist has checked this. Refereed: [A-SECOND](A-SECOND.md) section 3. Checks: [`a3_ref_packet.py`](a3_ref_packet.py), [`a3_ref_trace.py`](a3_ref_trace.py).

**Answer.** The $\kappa^3$ theorem survives, with no fatal error found. One listed way out ($1/r$ tails) is FALSE. The core is one line: *a steady pull must hand over momentum for ever, but lattice momentum is bounded.* A short trace argument extends it to interacting matter.

| Item | Verdict | Prior status |
|---|---|---|
| $\kappa^3$ failure, free matter, finitely many bands | Fine | Partly implied (section 5) |
| "Only labels and energy *can* be charges" | Wording: *aren't excluded* | No earlier example found |
| Way out "$1/r$ tails" | **FALSE** | – |
| One theorem for both field contents | Works, with one extra assumption | Ingredients known |
| Interacting matter | PROVED, unrefereed | No earlier example found |

## 1. An elementary route

Put one packet in a weak uniform field $E^c$.

- **Matter.** Order $\kappa^2$ fixes the coupling, so $\dot k=E^cq_c(k)$. Matter gains $P'(k)\,E^cq_c$.
- **Field.** The field jumps by $\kappa q_c$ across the packet. Its momentum flux depends on the field alone. So it loses $\sum_cT_c(E)\,q_c(k)$, where $T_c$ can't know $k$.

Matching for all $k$ is A-SECOND's step 4, for **any** field energy. Slow packets with $P\approx k$ fix $T_c=E^c$. So $P'=1$ everywhere, which a periodic $P$ can't obey.

**Exact simulation (NUMERICAL).** $h=1.5-0.5\cos k$, $P=\sin k$, energy-type pull $\frac12\{1+gx,h\}$, starting at $k=0.8$:

| Bloch periods | Field gives | Matter gains |
|---|---|---|
| 0.02 | 0.1008 | 0.0736 |
| 1 | 6.28319 ($2\pi$) | 0.00000 |
| 3 | 18.84956 ($6\pi$) | 0.00000 |

After each period the packet is *exactly* back where it started, yet the field has paid one reciprocal-lattice unit. This is umklapp.

## 2. Attacks

| Attack | Result |
|---|---|
| Redefine $P\to P+\kappa E\cdot Y$ | Fails: adds only $[Y,H]$ or $[Y,P]$, with no diagonal part |
| Hopping dressed by $e^{i\kappa q(k)A}$ | Already the general case |
| Compact links | Worse: whole-number charges make a continuous $P(k)$ constant |
| Time-dependent links | Uniform ones are the field $E$. Discrete time isn't covered |
| Band mixing, Wannier–Stark ladders | Covered by Theorem A. Two bands with strong tunnelling: field gives 19.18, matter ends at $-0.61$ |
| Topological pumping | Winds position, not $P$ |
| Infinitely many bands | **A real escape** (section 3) |
| Energy as charge | Balances here, since $\dot\omega=v\,\dot k$. Closure beyond $\kappa^2$ is unchecked |
| Structure functions that depend on matter, or survive at zero field | Not covered |

**$1/r$ tails (PROVED).** $P=k$ with a jump is still bounded, so Theorem A kills it. The miss, $P'-1$, has matrix elements of size one at every distance.

**Approximate closure.** The bracket misses by $\kappa^3Eq\,(ka)^2/2$ for the simplest $P$, or $(ka)^4/6$ at reach two. At $k=0.3$ that is 4.5% or 0.14%. So only exact closure is forbidden.

## 3. One theorem

> **Theorem A (PROVED).** Let $H\ge\omega_{\min}>0$ and a bounded $P$ act on one-particle states. Let $K$, the first moment of energy density, be self-adjoint. Then $i[K,P]=-H$ is impossible.

*Proof.* Let $P_s=e^{isK}Pe^{-isK}$. Then $dP_s/ds=-e^{isK}He^{-isK}\le-\omega_{\min}$, so $\langle P_s\rangle$ falls without limit. But $\|P_s\|=\|P\|$. ∎

It needs one bracket, where A-DRESS Theorem 2 used two. It needs no translations or band count. Einstein's fields force this bracket at $\kappa^2$. Extra fields force it at $\kappa^3$ if the structure functions take their continuum values. A-SECOND's version doesn't assume those values, but needs a regular lattice and finitely many bands.

**Exact constructions: no clash found.**

| Construction | Why it is allowed |
|---|---|
| Kogut–Susskind type gauge theory | On-site labels |
| [Fracton–elasticity duality](https://arxiv.org/abs/1711.11044) | Charges are defects. Momentum is a field there |
| [Glasser and Qin](https://arxiv.org/abs/1902.04396), lattice Poincaré gauge theory | Acts on extra components inside each site, by a "non-unitary representation" |
| [Waelbroeck and Zapata](https://arxiv.org/abs/gr-qc/9311035) (abstract) | Topological, no local degrees of freedom |
| 3D gravity with point particles | Momentum is a label (my reading; no source opened) |
| Gauging discrete translations | Charge is $e^{ik}$, not real-valued |

**The infinite-band escape exists.** [Shao and Sopenko](https://arxiv.org/abs/2611.05329) (November 2026) build a nearest-neighbour lattice fermion with infinitely many states per site and "the exact Poincaré spacetime symmetry". Its bands $\pm(k+2\pi N)$ never close. **Must cite.** The dividing line is *finitely many states per site*, not "lattice".

## 4. Interacting matter

Quasi-momentum being defined mod $2\pi$ doesn't settle it, because $P$ need not generate the lattice shift. A trace does.

Take a regular lattice with finitely many states per site, and $p_x$ traceless with finite range. Write $P=\sum p_x$, $D=\sum x\,p_x$, and $\langle A,B\rangle$ for the normalised trace of $AB$ per site.

> **Lemma B (PROVED, unrefereed).** $\langle i[D,P],P\rangle=0$. So $i[D,P]=\lambda P$ with $\lambda\ne0$ forces $P=0$.

*Proof.* $i[D,P]=\frac i2\sum_{x,y}(x-y)[p_x,p_y]$ is local. On a finite block, $\mathrm{tr}([D,P]P)=\frac12\mathrm{tr}[D,P^2]=0$, and edge terms are negligible per site. So $\lambda\langle P,P\rangle=0$. Anchoring each term at its first site makes $\langle P,P\rangle$ a sum of squares. ∎

**Extra fields.** Steps 1 and 2 of A-SECOND hold for interacting matter. Let the momentum field act on momentum itself. The continuum rule needs $i[D,P]=-P$, up to dressings $i[Y_0,P]$ and $i[H,Y]$, which also have zero overlap with $P$. So closure fails at $\kappa^3$ for **any** finite-range interaction. At infinite temperature the miss is at least 100%.

**Einstein's fields.** For conserved $J=i[K,H]$, the same algebra gives $\langle i[K,J],H\rangle=-2\langle J,J\rangle\le0$. Exact boosts need $i[K,J]=+H$, so $+\langle H,H\rangle>0$. Contradiction. This extends A-DRESS Theorem 2 to interacting spins and fermions.

Exact arithmetic agrees: zero overlap for six random densities, and $-24=-24$ for an XXZ chain.

**Limits.** Bosons with unlimited occupation and exponential tails aren't covered. Neither are general structure functions, unless $P$ has zero overlap with the other charges.

## 5. Prior work

| Source | What it has | Implies ours? |
|---|---|---|
| [Ranard, Walter and Witteveen](https://arxiv.org/abs/2012.00741), Corollary 6.1, "No-go for local momentum densities" | No sufficiently local $P$ on a spin chain has $e^{iP}$ = one-site shift. A $1/r$ one does | **Must cite.** Free, one dimension: yes, once closure gives $P'=1$. Interacting: no |
| [Gross and others](https://arxiv.org/abs/0910.3675) | The index behind it | As above |
| [Lucas](https://arxiv.org/abs/2612.15863) (December 2026) | Quasilocal *emergent* momentum density in dilute fermions, with tiny loss | No. **Cite** for approximate closure |
| [Cheng and Seiberg](https://arxiv.org/abs/2211.12543), [Seiberg and Shao](https://arxiv.org/abs/2307.02534) | Anomalies of discrete lattice translation | No. Text search found no momentum-density claim |
| [Kapustin and Spodyneiko](https://arxiv.org/abs/1904.05491) | No equilibrium energy currents | No |
| [Gioia and Wang](https://arxiv.org/abs/2112.06946), closing remarks | Ask whether translation can be "treated as an onsite symmetry and gauged" | **A nearby open question** |
| [Jacobson and Mattingly](https://arxiv.org/abs/hep-th/9908099) | Bloch oscillation of lattice modes near a black hole | Same physics, fixed background |

We found no earlier trace argument of this kind. It may be folklore.

**Search limits.** 29 December 2026, about 30 arXiv, web and Zenodo queries. Papers were read in part. Citations weren't followed. Bistritzer–Gefen wasn't found.

## Safe wording

> With finitely many states per site, finite-range rules and continuous time, momentum can't be the charge of an exact Gauss law with the continuum's structure functions. On-site labels and energy aren't excluded. Nor is gravity that closes only at long wavelength.

## Verdict

**Alive**, as a short theorem paper. It doesn't meet the project's bar. **Chance a further round gives something specialists would use: 40 out of 100.**

**Best next calculation.** Referee Lemma B and its dressing step blind. Then try exponential tails and general structure functions.

**What would change our mind.** An earlier trace argument, or a finite-range model with finitely many states per site where $i[D,P]=-P$.
