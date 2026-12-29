# Must different particles have different top speeds on a lattice?

D269 · 29 December 2026 · Claude Code agent, blind solver. No specialist has checked this.

## Answer

No. A lower bound on |c_1 − c_2| set by the couplings alone is **FALSE**. There are lattice systems with positive probabilities, unitary evolution and finitely many states per site in which every species gets the same top speed, at any coupling. The reason is structural: the Hamiltonian is H = −(1/a) log T, where T is the transfer matrix of a four-dimensional Euclidean lattice with equal steps in space and imaginary time. The 90° rotation that swaps those two directions fixes every speed at once.

The price: among all short-range Hamiltonians, these are special points.

## What "no tuning" has to mean

- **Open-set version.** c_1 = c_2 should survive every small local change to H. It doesn't. Take two decoupled species and add ε times a hopping term for species 1: c_1 moves and c_2 stays. So equality never holds on an open set around such points. **PROVED** for decoupled species, and expected at weak coupling by the usual power counting.
- **Symmetry version.** c_1 = c_2 should survive every small change that respects a stated symmetry. The model below passes, but its symmetry acts on the history of the system, not on its states at one time.

## The model

On Z⁴, use only on-site and nearest-neighbour (or single-plaquette) weights that are symmetric under all 384 signed permutations of the axes, W4. Slice along one axis:

T = e^{−V/2} e^{−K} e^{−V/2}, H = −(1/a) log T, U(t) = e^{−iHt} for real t.

Examples are Z_N gauge links, Wilson fermions and spins.

**Same speed: argument.** Rotating time into space leaves each species' inverse propagator Γ_a(p) unchanged. W4 allows exactly one quadratic form, Σp_μ² (**PROVED**; counted in `d_blind_tensors.py`). Hence

Γ_a = Z_a(p² + m_a²) + b_a a² Σp_μ⁴ + b_a′ a² (p²)² + …

The coupling-dependent factor Z_a multiplies time and space together, so c_a = 1 for every species, with c_a² = 1 + O(m_a²a²). For Wilson fermions W4 likewise allows one kinetic term, and for gauge fields one F² term. The absence of a dimension-4 violation is **PROVED** by symmetry. That b_a stays finite, up to logarithms, is standard to all orders in perturbation theory (**KNOWN**) and assumed beyond it.

**One-loop check (NUMERICAL).** For a Yukawa theory in 3+1 dimensions I took equal tree-level speeds and time step 1/ξ:

| ξ | c²_scalar − c²_fermion, divided by g² |
|---|---|
| 1 | 0 (to all printed digits) |
| 2 | 0.0115 |
| 4 | 0.0204 |
| 8 (towards an ordinary Hamiltonian) | 0.0255 |

Of the steps tried, only ξ = 1 gave zero.

**Finite-state check (NUMERICAL).** I coupled two different Ising species in 1+1 dimensions and diagonalised a ring of 9 sites, at coupling 0.05. The isotropic model gave c² differences of −0.006, −0.001 and +0.006 as the masses fell; the last is finite-size error. An ordinary Hamiltonian with matched free speeds gave −0.044, −0.026 and −0.023. The rings are small, so this is only suggestive.

## Checks

- **Positivity and unitarity.** For Z_N links with weight e^{β cos θ}, all Fourier coefficients are positive, so T > 0 (**PROVED**). Then H is self-adjoint and U(t) is unitary. For Wilson's gauge theory with fermions, strict positivity is **KNOWN** (Lüscher 1977). I haven't checked the finite-group version line by line.
- **Energy.** T is bounded on any finite volume, so H is bounded below (**PROVED**).
- **Finite states.** Z_N links, spins and fermions qualify. For large N, four-dimensional Z_N gauge theory has a massless photon phase (**KNOWN**, Fröhlich and Spencer 1982). For SU(3), the finite subgroup S(1080) reaches about 0.08 fm with a modified action (1906.11213, abstract), not zero. A plaquette weight (1 + β Re tr U/(nN))^n with β < n keeps exact SU(N) symmetry, a positive T and finitely many electric states per link. The spacing then shrinks only as n grows (**CONJECTURE** for that scaling).
- **Locality, free fields.** H is not nearest-neighbour. For free scalars it depends on E² and E/sinh E, which are analytic in momentum even at zero mass, so couplings decay exponentially (**PROVED**; seen numerically over 11 decades).
- **Locality, interacting.** Let T(s) = e^{−sV/2} T_0 e^{−sV/2}. Then H′(s) = g(ad_H)V with g(x) = (x/2) coth(x/2) (**PROVED**, checked to 10⁻⁹). The nearest poles of g are at ±2πi, so H′ averages V over real time with weight falling as e^{−2π|t|}. Lieb–Robinson bounds then make H exponentially local at each order in s, for bounded V and an exponentially local free fermion or spin T_0 (**PROVED** in outline; unrefereed). At finite s this is a **CONJECTURE**, because my estimates lose too much at each step to sum the series. On a non-integrable 11-site chain, terms of range r fell about sevenfold per site (**NUMERICAL**).
- **Stability.** Stable against any change to the W4-symmetric weights. Unstable against generic changes to H: a perturbation of strength ε splits speeds by order ε. Cutting off H's tail at range R should cost about e^{−μR}.
- **Leftover violations.** For a massless free field, E² = p² − (a²/12)(p⁴ + Σp_i⁴) + …. The group speed falls short of 1 by (pa)²/6 to (pa)²/4, depending on direction. For mass m, c² = ma/sinh(ma) ≈ 1 − m²a²/6. Violations reach order one at E ~ 1/a.
- **Chiral matter.** Vector-like matter is fine. A finite domain-wall slab keeps W4 and finite states, with mixing that shrinks with thickness. Removing the mirror particles in a chiral gauge theory remains open. Free overlap fermions are reflection positive (**KNOWN**, Kikukawa and Usui 2010), but the gauged case isn't covered there.

## A second route that is stable

If the long-distance theory is an interacting conformal theory with a single stress tensor, then any other spin-2 operator has dimension above 4. A speed difference is such an operator, so it fades as (E/Λ)^(Δ−4) (**KNOWN**; Bednik, Pujolàs and Sibiryakov, 1305.0011). This holds on an open set of Hamiltonians, given a suitable fixed point. At weak coupling the fading is only logarithmic, which they say is too slow for experiment.

## What gravity changes

W4 alone isn't enough for a graviton: it allows 9 two-derivative terms where full rotations allow 4. Adding linearised coordinate invariance leaves exactly one (**NUMERICAL** count), so the graviton would then share the common speed. I know of no finite-state lattice with that invariance. Euclidean gravity's action is also unbounded below, so T > 0 is in doubt.

## What was already known

One short search, 29 December 2026. Most of this is not new.

- Collins et al. (gr-qc/0403053) explicitly study a cutoff in real, Minkowski space, unlike the usual Euclidean one.
- Gambini, Rastgoo and Pullin (1106.1417) used an equal-step Euclidean lattice to argue the effect can be small.
- Polchinski (1106.6346) agreed that its rotations forbid the dangerous terms, but objected that "a lattice propagator has an analytic structure not consistent with unitarity".

That objection fails for nearest-neighbour, reflection-positive actions if one evolves with H = −log T instead of continuing the lattice propagator in energy. It holds for many improved actions (Lüscher–Weisz 1984). I found no paper making this reply or the locality argument. For Lüscher, Lüscher–Weisz, Fröhlich–Spencer and Kikukawa–Usui I read abstracts only.

## Verdict

Top speeds need not differ. Equal speeds follow from a hidden space–imaginary-time rotation, or approximately from strong coupling. The first needs a special H, so the question becomes "why this H?" This doesn't meet the project's bar.

**Weakest step:** exponential locality of log T at finite coupling, in three dimensions and near the continuum limit.

**Best next calculation:** prove or refute that locality with a convergent expansion, starting with 3+1-dimensional Z_N gauge theory plus Wilson fermions. If it fails, the model breaks the problem's own rules.

Scripts: `d_blind_oneloop.py`, `d_blind_ising.py`, `d_blind_local.py`, `d_blind_tensors.py`.
