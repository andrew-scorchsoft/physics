# How hot can matter get before relativity must fail on a lattice?

D264 · 29 December 2026 · Claude Code agent, route T. No specialist has checked this.

## Short answer

- **The kill mostly works.** In the simplest hopping model relativity is 10% wrong by a tenth of $\hbar c/a$, long before the count of states matters. $N$ identical free flavours give the same temperature for every $N$.
- **But $q$ isn't irrelevant.** There is an elementary ceiling (below) that needs neither the spacing nor the speed. The more states per site at a fixed energy budget, the *lower* it is.
- **For the real universe it adds nothing today.** The hottest measured matter limits grain size nearly $10^{11}$ times less well than cosmic rays do.

This isn't relativity breaking down in nature. It says where a grainy model stops imitating it.

## The momentum rule

A relativistic fluid nudged to velocity $v$ carries momentum $(e+p)v$. So with $c=1$, its static momentum response, which is $\langle P^2\rangle/VT$, is
$$\chi_{PP}=e+p=Ts .$$
KNOWN; rederived here. For massless free particles, $\chi=\frac1d\int(-\partial_Ef)E^2=\frac{d+1}{d}\,e=e+p$ after one integration by parts.

A lattice has no exact momentum density. Relativity equates momentum with energy flow, so I used the energy current, $J_E/c^2$.

## Trying the kill

**Free fermions** ([t_free.py](t_free.py), exact sums, $a=1$):

| One-dimensional model, two states per site | Momentum rule 10% wrong at | $s$ reaches $\ln q$ if CFT continued |
|---|---|---|
| Nearest-neighbour hopping | $0.099\,c/a$ | $0.66\,c/a$ |
| Straight band to the zone edge ($1/r$ hopping, one mover) | $0.59\,c/a$ | $1.32\,c/a$ |

For hopping, $\chi/(e+p)=1-\frac{14\pi^2}{15}(aT/c)^2+\dots$. This was derived by hand and matches the script. Every quantity scales with $N$, so $N$ drops out. **The kill succeeds here.** The number in front of $c/a$ depends on the model's design.

**Critical chain with $N$ states per site** (exchange $H=\sum P_{x,x+1}$, speed $2\pi/N$, central charge $N-1$). NUMERICAL, [t_sun.py](t_sun.py): random-vector sampling on rings of 8 to 16 sites. Checked against exact diagonalisation ($N=2$, 10 sites) to a few per cent. At $T=0.5\,v/a$:

| $N$ | $s/s_{\rm CFT}$ | $\chi/(e+p)$ | $s_{\rm CFT}$ reaches $\ln q$ at |
|---|---|---|---|
| 2 | 1.02 | 0.12 | $0.66\,v/a$ |
| 3 | 0.77 | 0.28 | $0.52\,v/a$ |
| 4 | 0.64 | 0.42 | $0.44\,v/a$ |

Here species grow as $N-1$ but capacity only as $\ln N$. So the ceiling falls relative to $v/a$, and "only the spacing matters" is FALSE as a general statement. Yet for $N=2$ the momentum rule is already roughly 20% off at $0.15\,v/a$, though that figure still drifts with ring size. The capacity limit is real but arrives late.

**"Spacing" isn't sharp either.** In one dimension, call two sites one site: $a$ doubles, $\ln q$ doubles, and the ceiling in units of $c/a$ doubles, with the same physics. Only $\ln q/a^d$, the states per volume, survives relabelling.

## What survives

Take a translation-invariant lattice in $d$ dimensions, $q$ states per site, and no conserved charge with a chemical potential. Per site, let $e_0$ be the ground energy and $e_\infty$ the plain average over all states. Set $W=e_\infty-e_0$, the energy budget. Measure $e$ and $p$ (per site) from the ground state. If local terms have norm at most $J$, one per site, then $W\le2J$.

**1. Capacity. PROVED, trivial.** $s\le\ln q$ per site. So $k\,g\,(aT/c)^d\le\ln q$ for $g$ light species, where $s=kgT^d/c^d$ per volume. In three dimensions $k=2\pi^2/45$.

**2. Energy ceiling. PROVED, three lines.**

- The Gibbs variational principle, tried on the all-states average, gives $p\ge T\ln q-W$.
- Any fluid obeys $e+p=Ts\le T\ln q$.
- With $p=we$, the second line gives $p\le\frac{w}{1+w}T\ln q$. Combine:

$$\boxed{T\le(1+w)\,\frac{W}{\ln q}\le\frac{2(1+w)J}{\ln q}}\qquad\text{equivalently}\qquad w(T)\ge\frac{T\ln q}{W}-1 .$$

So radiation-like matter ($e\ge dp$) needs $T\le(1+\frac1d)W/\ln q$. Better, *any* fluid whose sound never outruns light needs $T\le2W/\ln q$. If $dp/de\le1$ from zero temperature up, then $p\le e$, so $w\le1$. Above that line pressure exceeds energy density. $\blacksquare$

**In words.** Extra states at a fixed energy budget wake up sooner, and swamp the fluid.

**Checks.** All computed values obey the bound on $w$. For hopping fermions the ceiling is $0.92\,c/a$ and $p$ passes $e$ between $0.3$ and $0.5\,c/a$. For $N=2$ to $4$ the ceilings are 0.81, 0.90 and $0.99\,v/a$. So it is loose, by nearly ten times against the momentum rule.

**How much is this worth?** Both steps are textbook. It only beats $c/a$ when $W/\ln q\ll c/a$: many states crammed into a small energy range. Infinite $q$ and unbounded energy escape it, which fits [Shao and Sopenko](https://arxiv.org/abs/2611.05329), who get exact Poincaré symmetry that way.

## Who has what (searched 29 December 2026)

arXiv API, web, INSPIRE citations of the c-d paper, and Zenodo.

| Opened | What it has |
|---|---|
| [Latorre and Sierra 2403.17242](https://arxiv.org/abs/2403.17242) | Conjecture: central charge at most $q-1$ for nearest-neighbour chains. Uses ground-state entropy $\le L\ln q$. No temperature. Seven citing papers seen by title only |
| [hep-th/0203083](https://arxiv.org/abs/hep-th/0203083), eqs 14–17 | Puts a cut-off CFT at $T\sim\Lambda$ and reads off about $c$ degrees of freedom per site. This is ceiling 1, as an estimate |
| [Maas, lattice lecture notes](https://static.uni-graz.at/fileadmin/_Persoenliche_Webseite/maas_axel/lattice2020.pdf) | "there is a maximal temperature, 1/a", for discrete-time lattices |
| [2301.10721](https://arxiv.org/abs/2301.10721) (abstract) | A momentum cutoff in a quark model gives "superluminal speed of sound" when hot. Close to our mechanism in one model |
| [Brustein and others, hep-th/0404230](https://arxiv.org/abs/hep-th/0404230) | $T_{\max}\sim M_{\rm Planck}/\sqrt N$ from black holes and entropy bounds. More species lower the ceiling, but gravity does it |
| [0712.0891](https://arxiv.org/abs/0712.0891), [1503.04354](https://arxiv.org/abs/1503.04354) | Minimal length or capped energy limits hot matter |
| [2110.06942](https://arxiv.org/abs/2110.06942), [2508.00061](https://arxiv.org/abs/2508.00061) (abstracts) | States per site needed for quantum simulation, by dynamics and field size, not temperature |

We found no earlier example of ceiling 2 written this way. Experts would probably call it obvious. Not searched well: books and older solid-state work.

## Real-world reading

Ceiling 1 turns hot matter into a minimum number of qubits per volume, $s/\ln2$, if matter lives on sites.

- **Heavy-ion collisions.** A [fitted model of LHC lead collisions](https://arxiv.org/abs/2412.09671) (figure 1, read by eye) has a space-averaged starting temperature near 0.52 GeV, and a hottest spot near 0.66 GeV with a wide band. [Lattice QCD](https://arxiv.org/abs/1407.6387) gives $s/T^3=17.1$ at 0.4 GeV; I assumed the same above that. The result is about 450 qubits per cubic femtometre at 0.52 GeV. With one qubit per site, $a<0.13$ fm, or $\hbar c/a>1.5$ GeV.
- **Existing limits are far better.** [Beane, Davoudi and Savage](https://arxiv.org/abs/1210.1847) get $\hbar c/a\gtrsim10^{11}$ GeV from cosmic rays, for one kind of lattice fermion. [LHAASO](https://arxiv.org/abs/2402.06009) puts quadratic speed changes above $7\times10^{11}$ GeV.
- **The early universe.** Papers quote [about $10^{15}$ GeV](https://arxiv.org/abs/2505.13387) as an upper limit on the temperature after inflation, and use 4 MeV as the floor. If $10^{15}$ GeV were ever confirmed, with the Standard Model's 106.75 species, we'd need 68 qubits per thermal volume $(\hbar c/T)^3$. One qubit per site would mean $\hbar c/a>4\times10^{15}$ GeV. That would beat the quadratic limit thousands of times over.
- These limit $\ln q/a^3$, never $a$ alone. Big enough sites always escape.
- Ceiling 2 gives no number for nature: nobody knows $W$.

**For quantum simulation:** a lattice holding a plasma of $g$ species needs at least $0.63\,g$ qubits per thermal volume, and an energy budget per site of $W\ge\frac34T\ln q$. Both are floors. Accuracy will usually ask for more.

## Leaves open

- A proved ceiling from the momentum rule itself, the test that fails first.
- Can any local $q$-state model keep the momentum rule to 1% right up to a fixed fraction of its capacity limit? The straight band gets to 28%, using long-range hopping.

## Verdict

**Known in substance.** "Only the spacing" is false in general but nearly right in practice. Ceiling 2 is correct, short and loose: a remark, not a paper. It doesn't meet the bar.

**Chance a further round gives something specialists would use: 8/100.**

**Best next calculation:** the second open question, for finite-range free fermions. Minimise the error in $\chi/(e+p)$ at given range and bands per site. Do extra states buy temperature more cheaply than a finer lattice?

**What would change my mind:** a realistic simulation scheme with $W/\ln q$ well below $c/a$, or direct evidence of a very hot early universe.
