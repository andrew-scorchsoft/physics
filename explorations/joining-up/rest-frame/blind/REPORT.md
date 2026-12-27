# Vacuum glow from a classical metric: blind derivation

Conventions: hbar = c = 1, signature (-+++), g = eta + h, S_int = (1/2) int h_{mn} T^{mn}.
Write f = h/2, so S_int = int f.T, and let the mean response be <f> = chi T, i.e. chi = D/2 with <h> = D T.
Fourier: P(p) for pair momentum p, m^2 = -p^2 = w^2 - k^2.
Code: `checks.py` (output `checks.out`), `glow.py` (output `glow.out`). No specialist or second person has checked this.
I did no literature search for priority. Sources opened are listed at the end.

## (a) Least total noise

**Setting.** At first order in the coupling, the amplitude operators ("Kraus operators") for a metric history f and hidden label j are

    A_{f,j} = a_j(f) + i a_j(f) int f.T + int b_j(f).T + ...

The middle term is the ordinary coupling. The b term is everything else. "Only loss of coherence, given the history" means that
the correlation of f with conj(a) b is real in position space: no extra unitary force correlated with f.
Nothing here is Gaussian. All noise statistics enter only through second moments, with inner product <X,Y> = sum_j int df conj(X) Y:

- metric noise: N = <f a, f a> (covariance of f = h/2, so N = S_h/4)
- decoherence kernel: K = <b, b>  (weight exp(-T_D K T_D/2), T_D = T_bra - T_ket difference)
- mean response: chi/2 = <f a, b>  (tilting the probability of f by T)

These are inner products of vectors, so the block matrix

    [ N        chi/2 ]
    [ chi^+/2  K     ]  >= 0 ,     equivalently  K >= (1/4) chi^+ N^{-1} chi.          (1)

For any tensor v (in particular v_{mn} = <state|T_{mn}(p)|0>), Cauchy-Schwarz plus AM-GM give

    **v^+ (N + K)(p) v >= |v^+ chi(p) v| = (1/2)|v^+ D(p) v|.**                       (2)

In metric units: S_h + 4K >= 2|D|. For a single channel the minimum is N = K = |chi|/2. For a matrix, the choice
N = (chi chi^+)^{1/2}/2 gives K = (chi^+ chi)^{1/2}/2, total noise "|chi|".

Condition (1) is linear and convex in (N, K), so averaging noise that breaks translation invariance over positions still obeys it.
It holds separately at each p, so memory and a preferred frame do not help.

For linearised GR, box hbar = -16 pi G T gives, for conserved v,

    N + K >= (8 pi G/|p^2|) | v*.v - |tr v|^2/2 |.

Check: a static density gives 4 pi G/k^2, which is the Diosi-Penrose kernel, the known least-decoherence Newtonian case.

**Exact excitation probability.** From the vacuum, to first order in G,

    P(0 -> s) = || i f_v a + b_v ||^2 = v^+(N+K)v - (dissipative part) >= |v^+chi v| - Im v^+chi v,     (3)

with Im chi > 0 meaning that matter loses energy into the metric. So the correct statement for creation has a subtraction.
It vanishes when chi is real, as Einstein's is off the light cone. (A quantum field has N = |Im chi|, so P can be 0. A classical one needs |chi|.)

## (b) Least photon-pair rate

Maxwell's T is traceless and conserved, so only the spin-2 part matters: v^+chi v = -(8 pi G/m^2) v*.v.
Explicit polarisation vectors give sum_pol |<k1 k2|T|0>|^2 = 2 m^4 in every frame. With two-body phase space 1/(8 pi) and 1/2 for identical photons,

    Tr W(p) = m^4/(8 pi).

(This also reproduces Gamma(KK graviton -> 2 photons) = kappa^2 m^3/(160 pi), eq. 46 of hep-ph/9811350, with that paper's normalisation.)
Hence the rate density is (8 pi G/m^2)(m^4/8 pi) = G m^2 per d^4p/(2 pi)^4:

    Gamma >= (G/8 pi^3) int_0^Lambda k^2 dk int_0^{mu^2} m^2 dm^2 / sqrt(k^2 + m^2)

    **Gamma_min = G mu^4 Lambda^2 / (32 pi^3)**        (mu << Lambda; hbar = c = 1)

Power per volume: G mu^4 Lambda^3/(48 pi^3). Each pair shares its energy uniformly, so the photon spectrum is
dn/(dE dV dt) = G mu^4 (Lambda - E)/(8 pi^3). Anything outside the window adds a non-negative amount, so this is a true minimum
for the stated window. It is dominated by m near mu and k near Lambda.

## (c) Exactly invariant mean response: disproved

On conserved tensors an invariant, causal response is F(p^2) P_2 + F_0(p^2) P_0. Light sees only F. By (3), whatever frame the noise has,

    dGamma >= [|F| - Im F](m^2) * m^4/(8 pi) * dm^2 d^3k/(2 E (2 pi)^4).

The right side is Lorentz invariant and int d^3k/E over each mass shell is infinite (grows as k_max^2).
So the number of pairs per unit volume and time is infinite unless |F| = Im F for almost every m^2 > 0,
meaning the response at every timelike momentum is zero or purely dissipative.
An Einstein response F = -8 pi G/m^2 over any mass range fails this. **So no: a preferred frame in the noise alone cannot make it finite.** PROVED at this order, given the assumptions.

*The exception is real.* F = c/sqrt(p^2) (retarded) is purely dissipative for all m. With N = K = |chi|/2 it gives zero pairs.
In general |F| = Im F forces F = g(p^2)/sqrt(p^2) with g single-valued away from p^2 = 0, by reflection across the cut.
Exact Einstein, 1/p^2, is not of this form. Its static force law would be 1/r^3-like, not 1/r^2.

*Sketch, not a full proof:* if the response is also passive (F = int rho(s) ds/(s + p^2), rho >= 0) and Einstein's to accuracy eps
at spacelike momenta over many decades, then F is close to Einstein's at complex p^2 too. |F| - Im F is a convex function of F, so
Jensen's inequality with a Poisson kernel gives nearly the Einstein rate, averaged over m, at timelike momenta in that range.

A finite result is only possible through finite age: long-forming pairs have not yet appeared.

## (d) Numbers

Common assumptions: empty-space rate, constant per proper volume, u = CMB frame, age 4.35e17 s, flat LCDM (67.4, 0.315) where stated,
photons below about 1 MeV travel freely, no other background subtracted. Background: Gruber et al. fit (X-ray to MeV), Fermi-LAT isotropic fit (100 MeV up).

**Frame-dependent response, 1/mu = 52 um (mu = 3.79 meV).** Formation length is about 20 km, so it does not matter.
The glow rises as E^2(Lambda - E) and first hits the background near 2 Lambda/3.

| assumption | Lambda_max |
|---|---|
| glow = whole background, LCDM redshifting | 0.70 MeV |
| same, no redshift, age t0 | 0.43 MeV |
| glow = 10% of background | 0.37 MeV |
| glow = 3 x background (error in fit) | 0.97 MeV |

**Lambda is at most about 0.7 MeV (0.35 to 1 MeV), 1/Lambda about 3e-13 m.** Rate there: 1.4e-28 pairs/cm^3/s. Lambda_max scales as (background)^{1/3} mu^{-4/3}.

**Exactly invariant response.** With k < m^2 L/2 the rate is G L^2 mu^8/(256 pi^3) and the power is G L^3 mu^10/(960 pi^3).
The photons reach 1e12 to 1e14 eV, so they cascade. The ceiling is then the energy density of the isotropic gamma-ray background:
1.1e-6 eV/cm^3 (integrated Fermi fit) or 8.3e-8 (Berezinsky-Kalashev cascade limit).

| longest formation length L | shortest 1/mu |
|---|---|
| c t0 (question's rule, vacuum) | 230 to 300 m |
| 100 Mpc | 75 to 100 m |
| 10 Mpc | 38 to 49 m |
| c t0, no cascades, direct 100 GeV photons only | about 45 m |
| c t0, but keep only k where CMB light-by-light refraction (n-1 = 5.1e-43) is below m^2/2k^2 | 22 to 31 m |
| 10 kpc | about 5 m |

**Headline: about 250 m by the stated rule; 20 to 300 m is my honest spread, 5 m if formation is cut at galactic size.**
At 52 um the glow would overshoot by about 66 powers of ten. The answer moves only as (background)^{-1/10} and L^{3/10}.
The refraction row matters: at 1e14 eV the CMB changes a photon's effective mass squared by more than the pair's m^2, so the vacuum
calculation is not literally valid there. I cut those pairs out instead of modelling them.
For the invariant rows I used one age, not full redshift integration; the tenth power makes that a factor of about 1.1 to 1.2.

## (e) What to attack first

1. **That light's response to light is Einstein's at timelike momentum.** This does all the work and is untested. The 52 um torsion-balance
   result is static (spacelike p) and matter on matter. Light bending is a massive source acting on light. Nobody has measured light's stress
   sourcing the mean metric that acts back on light at pair momenta (m of order meV, k of order MeV). A response
   that is cut off in k, or purely dissipative, at timelike p escapes. In the invariant case causality plus passivity closes most of this gap,
   so there one must give up exact invariance, passivity, or the universality that carries the matter tests over to light.
2. **"The only other effect is loss of coherence."** Allow an extra unitary force correlated with the metric history and
   chi/2 in (1) becomes (chi + iY)/2, with Y free. Choosing Y to cancel can remove the glow, but light then feels something besides h,
   in effect a direct quantum interaction. That gives up the coupling assumption, not just a detail.
3. Not useful: changing the noise's form, memory, frame or statistics. (2) already covers them all.

## Checks done

- CP threshold K = chi^2/4N: smallest eigenvalue of the explicit bra-ket matrix changes sign exactly there.
- Bound (2): 3000 random complex 4x4 cases, none below 1. The polar choice attains it.
- Tr W = m^4/8 pi: explicit fields and polarisations in random frames. My first by-hand value, from memory of a graviton-width normalisation, was twice this. The explicit sum and the paper's own normalisation settle it.
- Rate: Monte Carlo over two-photon phase space agrees with the formula to 0.3% at Lambda/mu = 30 (0.9973(6) against 0.9972 by quadrature).
- Equation (3): real-time kernels for three causal responses give |chi| -/+ |Im chi| to 4 digits.
- Not independently checked: the Jensen sketch in (c), and the background fits beyond copying them from the papers. The part (d) code has no second implementation.

## Sources opened

astro-ph/9903492 (Gruber et al., fit in text); 1410.3696 (Fermi-LAT, I100 = 0.95e-7 /MeV/cm^2/s/sr, index 2.32, cutoff 279 GeV);
1603.03989 (Berezinsky and Kalashev, eq. 32); hep-ph/9811350 (Han, Lykken, Zhang, eq. 46). Titles only: 2203.01982 (decoherence-diffusion
trade-off, the general form of (1)), 1706.01856 (Newtonian least decoherence), 2002.11761 (52 um test).
