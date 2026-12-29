# T-BLIND: can a finite-dimensional lattice carry exact boosts?

D263 · 29 December 2026 · Claude Code agent, blind solver then searcher. No specialist has checked this. Sections 1 and 2 were written before any search; one later addition is marked.

## 1. Answer: no

**Setting.** Sites $x\in\mathbb Z^d$, matrix algebra $M_n$ (or CAR modes) per site, normalised trace $\mathrm{tr}$. Densities are translation-invariant (blocking allowed), Hermitian and made traceless. $K_a=\sum_x x_a h_x+W$, with $W$ a translation-invariant local sum. Relations hold as formal sums. $\langle A,B\rangle=\mathrm{tr}(a_0^\dagger B)$ is a positive inner product on translation-invariant sums, and $|A|=0$ only if $A$ is a constant. Tails: $\sum_{Z\ni0}|Z|^2(1+\mathrm{diam}Z)\|\Phi(Z)\|<\infty$ makes every sum below converge absolutely.

**Poincaré: impossible unless $H=P=0$. PROVED.** Required: $[K,H]=iP$, $[K,P]=iH$, $[H,P]=0$. Let $t(z,x,y)=\mathrm{tr}([h_z,h_x]p_y)$, antisymmetric in $z,x$, and $S=\sum_{x,y}x_a\,t(0,x,y)$.

1. Pair $h_0$ with $[K,P]=iH$ and use cyclicity: $S+\langle H,[W,P]\rangle=i|H|^2$.
2. Pair $p_0$ with $[K,H]=iP$, use antisymmetry, then translate: $-\tfrac12S+\langle P,[W,H]\rangle=i|P|^2$.
3. Both $W$ terms equal $\pm\langle W,[H,P]\rangle=0$.

So $|P|^2=-\tfrac12|H|^2$, and both vanish. ∎

- It covers interacting, free, spin, fermionic and truncated-boson models, any $d$, any speed $c$.
- Treating the trace as a Killing form in finite volume wrongly gives $-1$, not $-\tfrac12$: the weight $x$ makes edge terms bulk-sized.
- Translation invariance is not essential. Only differences $x-z$ enter once $[H,P]=0$, so uniformly bounded finite-range densities on any uniformly discrete point set work after volume averaging. Then energy variance per site is zero.
- **The failure is large.** With $W=0$, define $P:=-i[K,H]$, which is always local. If $[H,P]=0$ then
$$\big|[K,P]-ic^2H\big|\ \ge\ c^2|H|+2|P|^2/|H| .$$
So the algebra is never nearly true as an operator statement, only on low-energy states.

**NUMERICAL** (`t_blind_trace_identity.py`, exact Pauli algebra): $\mathrm{tr}(h_0[K,P])=-2i|P|^2$ for three random chains, two random square-lattice models and four XXZ chains. For XXZ at $\Delta=1$ the defect is $24.7|H|$ (floor 17; unit couplings, $c=1$).

**Galilei: impossible. PROVED.** $K=\sum x\,m_x+W$, $M=\sum m_x$ central, $[K,P]=iM$. For on-site commuting $m_x$, pair with $m_0$: $\mathrm{tr}(m_0[K,P])=\mathrm{tr}([m_0,K]P)$, whose moment part is zero; the $W$ part is $\langle W,[P,M]\rangle=0$. So $|M|=0$. For non-commuting $m_x$, $[K,M]=0$ paired with $p_0$ kills the same moment. A scalar $M$ also fails, since commutators of matrices are traceless.

*Infinite-dimensional sites do not help if $m_x=mn_x$ and $W=0$.* On a finite-particle sector, occupation states are eigenvectors of $K$, so $[K,P]$ has zero diagonal while $M$ has $mN$. This covers Bose–Hubbard models.

*They do help if the site holds a coordinate.* With $[q_x,p_x]=i$ per site, $H=\sum p_x^2/2m+V(q_x-q_{x+1})$, $P=\sum p_x$, $K=m\sum q_x$ obeys Galilei exactly, up to signs. The site index is then a particle label, not space.

**Dilatation $i[D,P]=-P$, $D=\sum xp_x+W$.** $d=1$: impossible, PROVED. $u(z,x,y)=\mathrm{tr}(p_z[p_x,p_y])$ is totally antisymmetric, so $F=\sum x\,u(0,x,y)$ obeys $F=-2F$. Hence $F=0$, but the algebra needs $F=i|P|^2$. For $d>1$, the same holds for each $D_a=\sum x_ap_{a,x}$ with $P_a$. It also holds for $D=\sum_aD_a$ if rotations $\sum(x_ap_b-x_bp_a)$ act correctly too and $[P_a,P_b]=0$ (hand count $(d-1)\sum_a|P_a|^2=-3\sum_a|P_a|^2$; proof not written out, so not claimed PROVED). For $D=\sum_aD_a$ alone, interacting $d>1$ is OPEN here. One-particle models are excluded, because at a maximum of $p_a(k)$ on the zone the gradient vanishes, so $p_a=0$ there.

**Free models and tails.** For one fermion band the algebra reads $hp'=h$, $hh'=p$ on a circle. A smooth periodic $p$ cannot have $p'=1$ around the circle. Exact solutions need a jump at the zone edge, so $1/r$ hopping (SLAC type). Even then $K$ sends a one-site state out of Hilbert space, and $k\partial_k$ flows off the zone edge, so it has no self-adjoint extension there. So for free bands $1/r$ tails evade the theorem but give no unitary boost. Added after the search: infinite-dimensional sites do allow exact Poincaré (Shao–Sopenko, below).

**What must be preserved.** The tracial state is the unique one on $\bigotimes M_n$, so every automorphism preserves it, with all infinite-temperature moments and $\ln n$ entropy per site. Finite-dimensional Lie algebras of translation-invariant local charges are therefore compact plus abelian (PROVED: $\langle\cdot,\cdot\rangle$ is invariant and positive). Boosts evade that lemma through the factor $x$, hence the separate proof. Physical reading (heuristic): a relativistic fluid has $\langle PP\rangle/V=T(e+p)=T^2s$, without limit; a finite site caps it.

## 2. Momentum density as a lattice gauge charge

- **Matter alone.** If $p(N)=\sum N^i(x)p_i(x)$ closes on vector fields, $N=\partial_a$ and $x_a\partial_a$ give the one-axis dilatation, so $p=0$ in any $d$. On a flat background, lapses $1$ and $x$ give Poincaré, so $h=p=0$.
- **Total generators.** The spatial part has true structure constants, so finite quantum-link gauge fields do not help. The bracket of two lapses contains the metric operator, so the theorem does not decide it.
- **Abelian translation gauge.** Commuting $p_i(x)$ is allowed, but then $[P_i,p_j(x)]=0$, so $P$ does not translate its own density. It is an internal charge.
- **Ways out.** Infinite-dimensional sites; a deformed algebra; or closure only on low-energy states.

## 3. Prior search (29 December 2026: web, arXiv API, one Zenodo/GitHub query)

| Source opened | What it has | Bearing |
|---|---|---|
| Ranard–Walter–Witteveen 2012.00741, Cor. 6.1 | No local $P$ with $e^{iP}$ the one-site shift (1D, tails faster than $1/r^2$); $1/r$ fermion exception | Closest. Assumes $P$ gives the lattice shift; no boost |
| Shao–Sopenko 2611.05329 | Lattice fermions with "exact Poincaré spacetime symmetry" and infinite-dimensional sites; says no-go theorems for chiral symmetry assume finite sites | Shows our finite-site assumption is needed. No finite-site Poincaré theorem seen |
| Thacker hep-lat/9809141; Yoshimura–Spohn 2004.07113 | $[K,H_n]=H_{n+1}$, a tower "instead of closing" | KNOWN for integrable chains; no general proof |
| Koo–Saleur hep-th/9312156; Zini–Wang 1706.08497; Osborne–Stottmeister 2107.13834 | Virasoro in a scaling limit | Consistent; abstracts and word search only |
| Jones 1607.08769; Kliesch–König 1805.04839 | Discontinuous limits of tree coarse-graining | Different obstruction |
| Bonechi et al. hep-th/9204054 | $q$-deformed Galilei for XXZ | A deformed way out |
| Wang 2009.09441; Grimmer 2205.07701; Levi et al. hep-th/0310013 | Discrete, representational or umbral Lorentz symmetry | Evade the assumptions |

Lewis et al. 2303.07649: abstract only (bandlimited fields, continuous translations). Not opened: Milsted–Vidal beyond the title, Verstraete–Cirac, Thacker's 1986 paper, Gomez–Ruegg–Zaugg.

**Status.** Galilei with on-site $M$: elementary, and implied by $[X,P]=i$ having no finite-dimensional solution. Poincaré and dilatation: we found no earlier example of the statement or the $-\tfrac12$ identity. Many experts would expect it. Who would care: people building exact lattice–continuum maps, and anyone positing lattice momentum or gravity constraints.

**Leaves open.** Dilatation alone in $d>1$. How many levels per site are needed for approximate Poincaré up to temperature $T$?

**Verdict: alive as a short lemma, not a breakthrough. Chance 30/100.** Best next calculation: turn $\langle PP\rangle/V=T^2s$ into a proved ceiling on $T$ for given site dimension. Mind-changers: an earlier trace proof, or an error in step 2.
