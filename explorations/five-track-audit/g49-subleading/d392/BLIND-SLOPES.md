# Blind slopes S_0, S_1, S_2 from the D(-1)/D3 cylinder with flux

Status: conventions and criteria saved before any numerical run. (A hand sketch of the structure existed by then, and it suggested zero. It is recorded here so nobody reads the criteria as fully blind to it.)

## Conventions
- chi^a = x^a/(2 pi sqrt(alpha')), SWY 2602.21281 above eq. (pipi). A stretched state has L_0 = chi^2 + s*eps + N.
- tan(pi eps) = 2 pi alpha' F in each of the two planes, with the dotted orientation. Light w modes: L_0 = chi^2 +- eps.
- A(chi, eps) is the cylinder, Z = exp A is what integrating out the mixed modes gives. Both are tested.
- T_n is the coefficient of F^{2n} after the eight lambda integrations. S_n is defined by T_n = T_n^light (1 + S_n chi^2 + O(chi^4)).

## Decision criteria
- ZERO: the small-chi expansion has no chi^2 term by an argument valid to all oscillator levels, and quadrature of the full theta-function integrand gives |S_n| < 1e-6, in both the connected and exponentiated versions.
- NON-ZERO: two independent evaluations agree on a value to 1e-4, and it is larger than 1e-4.
- UNDECIDED: anything else, or a Ward identity that fails its light-mode test, or a boundary or contact term that cannot be bounded.

(Criteria above unchanged since they were saved. Everything below was written after the run.)

## Result

**S_0 = S_1 = S_2 = 0, so 5 S_0 - 7 S_1 + 3 S_2 = 0.** By the criteria this is ZERO. CONDITIONAL on the Ward identity below, which is derived from the supercharge algebra and tested, but not worked out picture by picture. Given it, the absence of a chi^2 term is PROVED below at all oscillator levels, and NUMERICAL to 1e-9 on the full theta-function integrand. It holds for the connected cylinder and for its exponential. No specialist has checked it.

| | T_0 | T_1 | T_2 |
|---|---|---|---|
| light form (times one common constant) | chi^-12 | 7 F^2 chi^-16 | (126/5) F^4 chi^-20 |
| fitted S_n, exponentiated | 3e-10 | 4e-11 | -1e-12 |
| fitted S_n, connected | 6e-10 | 9e-11 | -2e-12 |
| first surviving relative correction, exponentiated | 1569.7 chi^12 | -(4 pi^2/21) chi^4 | -(5 pi^2/9) chi^4 |
| same, connected | 3139.4 chi^12 | -(2 pi^2/7) chi^4 | -(20 pi^2/27) chi^4 |

The light coefficients are for the exponentiated version; the connected ones carry an extra 1/(n+2). The chi^4 terms come only from arctan: F is proportional to tan(pi eps), not eps. Written in eps they vanish too.

## Derivation

**Which supersymmetries are the lambdas?** Not the ones the brief names. Green and Gutperle, hep-th/0002011 (3.19)-(3.20), and SWY section 2.2 agree: lambda is the goldstino of the eight supercharges Q^{+ dotted} broken by *both* branes, with or without flux. The eight preserved without flux are Q^{- dotted}. Dotted flux breaks those (GG 3.13: the gaugino shifts by F^+ xi-bar). The D3 then preserves only a mixture of Q^- and Q^+, and that mixture gives the Ward identity. The undotted theta modes play no part.

**Ward identity.** Write the D(-1) state as exp(lambda Q^+)|chi>. Then:
- Q^-|chi> = 0, {Q^+,Q^+} = 0 and {Q^-,Q^+} ~ P.
- The D3 with equal and opposite angles pi eps obeys <D3|(Q^- + i tan(pi eps) tau.n Q^+) = 0, because the spinor rotation is exp(2 pi i eps tau.n).
- So V(chi, lambda) = V(chi^a + c lambda tau.n Sigma^a lambda / tan(pi eps), 0).
- Integrating the eight lambdas gives T = const * tan(pi eps)^-4 (Laplacian_chi)^2 V(chi, 0), with the six-dimensional Laplacian.

It holds separately for A and for exp A. It was tested on the light modes, where V = chi^4/(chi^4 - eps^2), against two calculations that don't use it:
- the direct eight-variable Grassmann integral with random chi and F;
- SWY's own (wbar w)^4 followed by the w integral, which gives Gamma(2n+6)/(2n+1)!.

All three give 1 : 7 : 126/5.

**Cylinder.** A = int dt/t exp(-2 pi t chi^2) G, and up to sign
G = theta1(it/2)^2 theta1(it eps)^2 / [theta1(it(1/2+eps)) theta1(it(1/2-eps)) eta^6].
This was checked against NS minus R oscillator products built mode by mode.
- t to infinity: G goes to 4 sinh^2(pi t eps), the w modes at chi^2 +- eps and mu at chi^2.
- t to 0: G goes to 4 t^2 tan^2(pi eps), massless exchange.
- The eps^2 term is exactly 4 pi^2 t^2. Douglas et al., hep-th/9608024 (A.3), state the same exactness for D0/D4. It gives 1/chi^4, which is harmonic, so dividing by tan^4 is regular as the flux goes to zero. That is a real string-level test of the Ward identity.

**Why there is no chi^2 term, at any oscillator level.** Light modes contribute eps^{2k} chi^{-4k}. Massive modes start at L_0 = 1/2, so their eps^{2k} coefficient is O(e^{-pi t}) at large t up to powers, and O(t^2) at small t. Its integral is therefore analytic in chi^2 near zero. For k >= 2 the first correction to A is chi^{4k} relative to the light term, and k = 1 has none. Exponentiating replaces at least one factor chi^{-4k} by an analytic one, so corrections start at chi^8 before the Laplacians. Re-expanding eps in F mixes T_n with T_{n-1}, which is relative chi^4. Nothing gives chi^2.

## Is the combination invariant?

| change | shift in S_n | shift in 5 S_0 - 7 S_1 + 3 S_2 |
|---|---|---|
| T_n -> constant times T_n | 0 | 0 |
| chi -> chi(1 + a chi^2), T_n d^6chi a density | -4(n+1)a | **0** |
| same, T_n a bare function, no Jacobian | -(12+4n)a | -8a |
| chi-dependent overall factor (1 + c chi^2) | c | c |
| F -> F(1 + b chi^2) | 2nb | -2b |

So yes for a constant normalisation, and yes for the chi redefinition once the d^6chi Jacobian is kept. The weights 5, -7, 3 have exactly that property. It is **not** invariant under a common chi-dependent factor or a chi-dependent rescaling of F. A common factor cannot come from redefining lambda if its Berezinian is kept.

## What else could add to it

- **NS versus R.** At lambda = 0 each sector's massive part is separately O(e^{-pi t}), so neither hides a cancelling chi^2 term. With lambdas inserted, w and mu mix and the split has no meaning. The odd spin structure vanishes at lambda = 0 (transverse zero modes), and the Ward identity then removes it from the saturated answer.
- **Phase of chi.** None. The mu determinant is (chi^2)^2, and the lambda measure is SU(4) x SU(2) invariant, so T_n depends on chi^2 only.
- **Two lambdas colliding.** The pole is lambda epsilon Sigma^a lambda, which vanishes identically for one D-instanton (checked). Moving picture-changing operators gives total t-derivatives. These vanish at large t for chi^2 > eps and at t = 0 by the t^2 behaviour. This step is an argument, not a worked picture-by-picture calculation.
- **Lambda meeting the other boundary.** That is the contour move used above: it returns the tan(pi eps) factor, already included, which has no chi dependence.
- **Massless closed exchange.** 4 t^2 tan^2(pi eps) integrates to 1/chi^4 and is removed by the two Laplacians, up to terms at chi = 0. T_0 at chi^2 = 2, 4, 6 then matches the first massive closed level to 0.4%, 0.02% and 0.002%.

## Limits

- Constant flux only. Momentum-dependent vertices, the (wbar w)^2 coupling, its alpha' corrections, and discs with several F insertions beyond this cylinder are outside it.
- chi here is the exact D(-1) position. Another string-field variable changes the S_n separately, but not the combination, when T_n is a density.
- **Strongest objection:** the Ward identity uses on-shell closed-string supercharges acting on boundary states. A string-field vertex choice that dressed F by (1 + b chi^2), or the whole measure by (1 + c chi^2), would shift the combination by c - 2b. The cylinder in collective coordinates gives b = c = 0. This note does not show that SWY's string-field variables do the same.

What would settle that: the disc with one zero-momentum F, w, wbar and two chi insertions in SWY's string vertices, to read off b directly.

Check: `check_blind_slopes.py` (15 seconds).
