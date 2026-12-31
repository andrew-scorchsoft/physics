# The scattering side: what the light channels fix, and what they cannot

**Decision.** Scattering at fixed string energy does not determine c_half. It does determine an unavoidable half-order piece: every odd massive open-string level interferes with its own one-instanton correction at relative y⁻¹ᐟ². All these terms have the same sign, and their sum diverges logarithmically with energy. The missing number is one energy-independent contact, equivalently the high-energy remainder. No value, sign or cancellation of c_half is claimed.

Status: AI calculation, no specialist check. Independent of d367 and d367-blind, which were not opened. Primary sources: [SWY v1](https://arxiv.org/pdf/2602.21281v1), [LSWY](https://arxiv.org/pdf/1503.02077). The two-photon disc was already in our [D311](../d311/MIXED-DISK.md), [D313](../d313/RF2.md) and [D349](../d349/README.md). It is rederived here. We found no earlier use of it as a charged absorption or for D⁶F⁴ in our repo or in one web search. That is not a full prior-art search.

Units α′=1. s,t,u are string-frame. "Relative" means divided by SWY (3.16).

## 1. Powers of y by channel

Perturbative transitions to m open and c bulk quanta scale as T⁽⁰⁾ ~ y^(−c−m/2). For one D-instanton the measure is y⁻⁷ᐟ², each canonical photon disc is y⁻¹ᐟ² w̄w, and W=w̄w ~ y¹ᐟ². With W²dW left after the χ and odd integrals, n brane quanta give y^(−7/2−n/2+(n+3)/2)=y⁻². A closed disc on the D(−1) is O(1). So T⁽¹⁾ ~ y⁻² for every light final state allowed by the odd zero modes (power count). Since dμ=(64/a₂)|f|²v⁻³ with a₂=4π³/y, and R carries another factor y, a channel's share of R is y²T⁽⁰⁾T⁽¹⁾:

| Final state | T⁽⁰⁾ | Share of R at fixed energy |
|---|---:|---:|
| one massive open string, s=n | y⁻¹ᐟ² | **y⁻¹ᐟ²** |
| two brane quanta | y⁻¹ | y⁻¹ |
| one bulk quantum, transverse momentum q | y⁻¹ | y⁻¹, next correction y⁻³ᐟ² |
| more quanta | smaller | smaller |

The bulk correction comes from the form factor exp(−π²q²/W), q²/W ~ y⁻¹ᐟ². A bulk amplitude therefore does have its own half-order term, but it enters R too late. Changes of a resonance mass or width are also O(y⁻¹).

**Consequence.** No fixed-energy channel produces the leading R=1. SWY's leading amplitude is a polynomial with no cut. Its dispersive weight lies at energies that grow with y, as [ESCAPE](../d363/ESCAPE.md) inferred for the total.

## 2. The virtual correction, computed

A disc with one on-shell photon has no invariant, so it has no energy dependence. The first energy dependence comes from two photons and w̄w on **one** disc. With z the ratio of insertion points and M_i=f_i·σ the couplings of (3.7), free fields give the integrand

    (dz/z) [M₁·M₂ + ½[M₁,M₂]·(1+z)/(1−z)] ((1−√z)/(1+√z))^(−s).

The ∂X∂X and ψ⁴ double poles cancel. Terms odd under exchange cancel between the two orderings. Subtracting the retained w pole leaves (f₁·f₂)W g(s) with

    g(s) = −2ψ((1−s)/2) + const.

The constant depends on the stub. Its pole residue is fixed by the kinetic term h w̄w: −S_eff ⊃ q f_i·W + 2q² f_i·f_j W g(s_ij). The eight broken supercharges dress both terms alike, exactly as in (3.6)–(3.8). Fierz averaging gives f₁·f₂ f₃·f₄ → s²K. The radial integral with a=1/(16π³y) then gives, before dividing by the polynomial,

    Â₁ = 4π⁴y⁻² K { V + y⁻¹ᐟ² [ (16/3π²) Σ_{s,t,u} s²(g(s)−g(0)) + c_half V ] + O(y⁻¹) }.      (1)

Every other vertex of this order carries at most one photon per disc, so it contributes only to c_half. This uses the connected-disc expansion and D313 §5's list of vertices. It assumes no nonuniform boundary at this order. If such a boundary produced a logarithm, c_half would acquire a log y term.

**Checks.** The integrand was recomputed with explicit gamma matrices. Expanding (1) gives a charge-one D⁶F⁴ coefficient, free of the unknown constant:

    32π⁴ M_pl⁻¹⁰ e^(2πiτ) K stu.

The disc (5.3) has 2ζ(3)K stu/T₃ at this order, scaling as y³ᐟ² in Einstein units. If that is completed to the lattice sum Z₃ᐟ₂, the charge-one term is exactly the same 32π⁴. The completion is CONJECTURE and is a consistency check, not a proof. The agreement does test the factor 16/(3π²), sign included. The same chain with h(τ) returns 4π⁴ for (3.16).

## 3. The sum rule channel by channel

In the notation of ESCAPE, at t=0, the pole at odd n carries charged weight

    dτ_y(n) = (64 n/3π²) y⁻¹ᐟ²,   contributing  (64/3π²n) y⁻¹ᐟ²  to R.

* The interference is constructive at every odd level. Each level separately has a half-order share.
* The charged pole is proportional to K, so only spins J=0 and 2 appear. The neutral pole at level n reaches J=n+1. Thus partial waves J≥4 have no charged term at this order.
* Summing levels up to N gives (32/3π²) y⁻¹ᐟ² ln N. Truncating at N=y^p would create a spurious (32p/3π²) y⁻¹ᐟ² log y. That is an artefact of truncation, not evidence for a logarithm in R.
* The protected condition ∫dτ_y=0 cannot hold within these levels because all their weights are positive. Their charged second moment must be cancelled at higher energy.

So cancellation can occur only between light levels and energies outside the fixed-energy expansion. It cannot happen level by level. Writing S for the order-y⁻¹ᐟ² part of S_y(a),

    S(a) = c_half − (64/3π²) Σ_{n odd} a/[n(n²+a)],
    c_half = lim_{a→∞} [S(a) + (16/3π²)(ln a + 2γ + 2 ln 2)].                                   (2)

Take y→∞ before a→∞. The dispersion integral needs one further subtraction at this order. Even moments above the target are fixed, for example 56ζ(3)/(3π²) for the next one. The target itself is not.

**PROVED for the fixed-order data, given (1):** adding δ·V to the bracket changes c_half by δ and changes no cut at finite string energy. No list of light transition amplitudes can fix it. Exact unitarity might, but only through energies where (1) has broken down. The logarithm becomes comparable with the leading term when ln v ~ √y. That estimate is heuristic.

## 4. First missing matrix element

It is the energy-independent four-photon, charge-one contact proportional to KV at string-frame order y⁻⁵ᐟ². In the zero-mode integral it is the finite part, in one common stub scheme, of:

1. one photon with **w̄w w̄w**, including ξ¹ exchange;
2. one photon with **w̄wχχ** and its w̄μλ partner;
3. the constant in g(0);
4. the photon-independent corrections of the same order to the w, χ, μ, λ action and measure.

In units of ⟨W⁵⟩/⟨W⁶⟩=(4/15π²)y⁻¹ᐟ², coefficients of q²F²W, aqW F·W and qF·Ŵ enter with factors 20, 12 and 4. Here item 2 is reduced to qF·Ŵ after the χ and odd integrals. The redefinition w→(1+εF)w changes them by (2,−4,2), and 40−48+8=0. This makes explicit why no single disc constant is physical. The scattering dual is the constant in (2), carried by charged absorption above every fixed string level.

## 5. Three couplings

Write r=e^(−L/2) and the couplings Y, Y/r², Y/r⁴. On y^(−p) the INTERVAL combination multiplies by (r^(2p)−1)(r^(2p)−r²). It therefore kills 1 and 1/y and gives −r(1−r)² at p=½. For (c+d log y)y⁻¹ᐟ² it gives −r(1−r)²[c+d(log Y+L)]. INTERVAL (1) is verified. A term y⁻¹log y would survive, leaving an error of order Y⁻¹ᐟ².

Let ĉ=−√Y B/[r(1−r)²]. If |R−1−c_half y⁻¹ᐟ²−c₁/y|≤K y⁻³ᐟ² and each R has absolute error at most η, then

    |ĉ−c_half| ≤ (K/Y) r(1+r)(1+r³)/(1−r)² + 2η√Y (1+r²)/[r(1−r)²].                              (3)

The bound is two-sided and each term is sharp. For Y,9Y,81Y it is **28K/(27Y)+15η√Y**. Optimising L:

* Fixed Y with noise dominant: r³+r²+3r−1=0, r=0.296, step 11.4. The step 9 is within 1.2% of this.
* Fixed Y with K dominant: the step should be as large as feasible. With ρ=K/(ηY³ᐟ²)=1, 10, 100 the best steps are 13, 24 and 96.
* Fixed **largest** inverse coupling with K dominant: r=0.531, step 3.55.

If R→1 is accepted, two couplings Y,9Y suffice, with bound 2K/(3Y)+5η√Y. The third coupling protects against an unknown constant in the normalisation.

## 6. Normalisation

SWY use M_pl²=y¹ᐟ²/α′. Then T₃=y/[(2π)³α′²]=M_pl⁴/(2π)³ and a₂=1/(2T₃)=4π³/M_pl⁴. The DBI scalar contact is V/(4T₃), and the disc is 2K/T₃, so K_X=V/8. Also 4π⁴α′⁴y⁻²=4π⁴M_pl⁻⁸.

**The printed M_pl⁻⁴ is not an error.** SWY's second line uses dimensionless Mandelstams, s=M_pl⁻²s_dimensionful, which absorbs the other M_pl⁻⁴, while K keeps mass dimension four. With dimensionful s,t,u the coefficient is 4π⁴M_pl⁻⁸, as D363 uses.

Run `python -B check_scatter.py` (NumPy, SciPy, SymPy, mpmath, under 10 s).

## Left open

Can the exact amplitude be controlled at ln v ~ √y, where the charged weight behind R=1 may sit? Does supersymmetry fix the D⁶F⁴ function to Z₃ᐟ₂, making the test in §2 a theorem?
