# Proofs

Written by one AI. **Nobody has checked them.** Signature (-,+,+,+), p² = k² - w²/c². T is matter's stress divided by c², so it is a mass density. TT means the gravitational-wave part.

## 0. Setting

- Linear gravity around flat space. The waves obey (box h) = -16 pi G T^TT + noise, as in 2605.05375, but the noise may have any strength N(w, k) >= 0 at each frequency and wavenumber. N = 1/alpha is the plain theory. The noise is steady in time and uniform in space.
- **Classical** means that the whole history of h is a record that exists whether or not anyone reads it.
- K = 8 pi² G²/c³ and R_H = c/H0. q is the energy in noise-made waves today over the critical density.

**Lemma 1 (known: the trade-off, at each w and k).** The coherence between two histories of matter that differ by dT falls by at least exp(-integral of K |dT^TT|²/N).

*Proof.* From the history of h one can work out T^TT plus the source noise. The two histories of matter give two noise distributions with the same spread, shifted by dT. Positivity limits the coherence, record by record, to sqrt(P+ P-), so the total is at most the overlap, the sum of sqrt(P+ P-). For Gaussian noise with spectrum N that overlap is the exponential above. With N = 1/alpha it's the action's own loss, equation (100) of 2605.05375. ∎

It is a bound on matter's *total* loss, so links between the field's noise and its kicks on matter can't weaken it. For other noise with a finite spread the same bound holds for small dT (T05-34, section 1).

**Lemma 2 (golden rule).** Let D(w, k) be the loss kernel, so the loss is (1/2) D |dT|². A transition of energy hbar w happens upwards at the rate

Up = integral d³k/(2 pi)³ [D(w, k) - Im R(w, k)] |<f|T^TT(k)|i>|², with R = 8 pi G/(hbar p²).

R is general relativity's response. The part with Im R is half the ordinary rate A of graviton emission: A = (2G/5 hbar c^5) w^5 |Q|². So the sum of the D part is **Up + A/2**, and D >= 2K/N.

For a small system at rest, conservation gives T_ij(k -> 0) = -(w²/2c²) Q_ij, where Q is the matrix element of the traceless mass quadrupole. All binding forces are already in this. Averaged over directions the TT part keeps 2/5 of it. So, with u = w/c and g(w) the summed |Q|² per unit frequency,

**Up + A/2 >= (K/10 pi²) x integral of g u⁴ k² / N dw dk.** (1)

## 1. Theorem 1: noise that is quiet in waves must excite matter

After a time t, a wave of wavenumber k has the energy t <N>_k, where <N>_k is the average of N over the line F_t(w - ck) = sin²(x t/2) x 2/(pi t x²), x = w - ck. (Exact for an undamped oscillator.) So

**q = (R_H³/6 pi²) (t/t_H) x integral of k² F_t N dw dk.** (2)

**Theorem 1. PROVED (from the setting above, for a small system and without cosmic expansion).** For every N(w, k) >= 0,

q x (Up + A/2) >= (R_H³/6 pi²)(K/10 pi²)(t/t_H) x [ integral of k² u² sqrt(g F_t) dw dk ]².

*Proof.* Multiply (1) by (2) and use Cauchy-Schwarz. N cancels. ∎

- N may have holes, spikes, memory or a preferred frame. It may depend on p² only.
- It uses the trade-off at the **same** w and k for the waves and for matter. No link to still fields is assumed.
- The bracket falls only like log(wt)/sqrt(t). So the bound on q hardly depends on how long the noise has run.
- If N may be anything except that it stays level within |k - u| < delta u, then the same steps give q (Up + A/2) >= (R_H³/6 pi²)(K delta c/5 pi²) [integral of u^4.5 sqrt(g) du]².
- If N depends on direction, put the average over directions inside both integrals.

## 2. Theorem 2: noise that depends only on p²

**Theorem 2. PROVED (undamped waves, response 1/p² near p² = 0).** Let N depend on p² alone. Then these can't both hold:

- (a) each wave's energy settles down instead of growing for ever
- (b) matter with any quadrupole transition at all has a finite excitation rate.

*Proof.* At fixed k, near the light cone, dw is proportional to dp². The energy of a wave after time t is, up to constants, the integral of N(p²) sin²(p² tau)/(p²)² dp², with tau proportional to t. If it stays bounded for all t, then averaging over t shows that the integral of N/(p²)² near p² = 0 is finite. By (1), at fixed w, (b) needs the integral of 1/N near p² = 0 to be finite. Then Cauchy-Schwarz gives

(integral of dp²/|p²|)² <= (integral of N/(p²)²)(integral of 1/N) < infinity.

But the left side is infinite. ∎

*The case N = 0 on the light cone* is covered. If N falls as fast as |p²| or faster, matter is excited infinitely fast. If it falls more slowly, the waves keep growing. The same step for a scalar is in T05-34, section 4, B3.

**Remark (KNOWN in substance: Pearle 1999).** With (b) true and N(p²) not zero, the wave energy is infinite at any time t > 0. The energy of a wave depends on k only through t/k, times a power of k. For large k it is at least a constant times (t/k)², so the sum over k, of k³ (t/k)² dk, has no upper end. Some of this is like ordinary vacuum energy, so the growth in Theorem 2 is the safer statement.

**Remark (running with p²).** A wave of wavenumber k that has travelled for time t only samples |p²| up to about k/(ct). For k = 10^10 per metre and the age of the universe, that is the noise at lengths of about 10^8 metres. So a strength that runs with p² can't tell a short wave from a very long one.

## 3. Theorem 3: strength that depends on wavelength only

**Theorem 3. PROVED (linear action, slow matter, any mass density >= 0).** Let waves and still fields share one N(k), and let each atom's mass lie within a of its centre. If solids gain P watts per kilogram or less, then

q >= (R_H³/6 pi²) (2/3) hbar² K/(2 pi²) x (3.33/a⁴)²/P.

*Proof.* Let s(k) be the rms size of an atom's form factor over directions, with s(0) = 1. Heat per kilogram is at least (2/3) hbar² K/(2 pi²) x integral of k⁴ s²/N dk, using alpha - beta >= (2/3) alpha. Cauchy-Schwarz against (R_H³/6 pi²) x integral of k² N dk gives J², where J is the integral of k³ s dk.

Bound J from below. Take f(r) = A (1 - r²/3b²) exp(-r²/2b²), with A chosen so that f(a) = 1. For b² > a²/3 it is at least 1 inside a. Its transform is A (2 pi)^1.5 b³ (kb)²/3 exp(-k²b²/2), at most C k with C = A (2 pi)^1.5 b⁴ e^(-1/2)/3. The atom's mass M is at most the integral of m f, which is at most C x integral of d³k/(2 pi)³ k |m(k)|, and so at most (C M/2 pi²) J. Hence J >= 2 pi²/C. The best b gives C = 5.93 a⁴ and J >= 3.33/a⁴. ∎

**Corollary. PROVED on the same terms, for atoms that are round on average.** Suppose only the wave part's N(k) is used, and matter moves at speed v through the frame in which N(k) is defined. Then the bound holds with 2/3 replaced by (4/15)(v/c)⁴. *Proof.* Moving matter has a stress rho v v. Its TT part, averaged over directions, is 4/15 of its square. ∎

## 4. What needs no waves at all (KNOWN)

If matter feels the whole noisy metric in the usual way, the total noise on it is at least the size of gravity's response at each w and k (Tilloy and Diosi 2017, and T05-34 section 4 with memory). For Newton's pull that's the Diosi-Penrose kernel. The published heat formula and 10^-10 W/kg then give a blur of at least 2.1 x 10^-12 m, for every noise function.

This floor can be beaten if the noise in the field and its kicks on matter are allowed to cancel (2611.17642, "Regime III"). Theorems 1 to 3 use only Lemma 1, so they aren't affected.
