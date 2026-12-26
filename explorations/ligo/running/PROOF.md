# Proofs

Written by one AI, second version. One hostile AI referee ([REFEREE.md](REFEREE.md)) checked the first version. It found Theorem 1 infinite as written and the headline short of one assumption. **A second referee ([REFEREE-6.md](../classical/REFEREE-6.md), part 6) then checked section 1's two tail bounds and the repaired Theorems 1 and 2, and found them right. Theorem 1 holds to leading order in k times size. The other repairs are unchecked.** The referee did confirm the floor and the 0.049 in section 1 for a second agent's version ([blind/REPORT.md](blind/REPORT.md)). No specialist has read any of this.

Signature (-,+,+,+), p² = k² - w²/c². T is matter's stress divided by c², so it is a mass density. TT means the gravitational-wave part.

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

**(Up + Down)/2 = Up + A/2 >= (K/10 pi²) x integral of g u⁴ k² / N dw dk.** (1)

## 1. The floor: noise plus loss (KNOWN in substance)

**Theorem 0. PROVED.** Suppose matter feels gravity only through a classical field phi = chi T + n, linear in the matter T. Let the noise n have spectrum S_phi(w, k), of any form. Let S_f be the extra loss of coherence once the field's history is given, not linked to n. Then S_phi S_f >= hbar² |chi|²/4, and so S_phi + S_f >= hbar |chi|. For slow matter under Newton's law, that is at least 4 pi hbar G/k² at every frequency below ck. A cold solid whose nuclei lie within a radius a then gains at least 3 hbar G/(2a³) watts per kilogram, however the noise strength runs.

*Assumptions:* linear theory; Newton's law down to a; the loss is noise and not friction; forces that don't depend on velocity. Here the loss factor is exp(-dT S_f dT/2 hbar²).

*Proof.* The product is Lemma 1's argument for phi: two histories that differ by dT shift the record by chi dT. The sum follows from x + y >= 2 sqrt(xy). In a thermal state, noise with a classical spectrum lifts the lower level of each pair as fast as it drops the upper one, and the lower is at least as full. So each pair gains energy on balance, and more noise at any frequency means at least as much heat. Replace the noise by its floor, which is flat in frequency. Then the sum over levels is the double commutator of H with the density, binding drops out, and the heat is (1/2) x integral of d³k/(2 pi)³ k² (4 pi hbar G/k²) |m(k)|²/M for each particle. By Cauchy-Schwarz the parts of a nucleus gain at least what the nucleus does as a whole. So per kilogram

**heat >= 2 pi hbar G x integral of m² d³x / M²,** averaged over the arrangements of its parts, with m the mass density about the centre. (0)

Cauchy-Schwarz inside the ball gives integral of m² >= M²/V. ∎

**If mass lies outside a.** With a share f of the mass inside a, the bound is f² x 3 hbar G/(2a³). *Proof.* The mass inside is fM, and what's outside only adds. Averaging over arrangements keeps it, because f² is convex. ∎

**With no edge.** If the mass has a root mean square radius s, heat >= 15 hbar G/(7 (7/3)^1.5 s³). *Proof.* Take R² = 7s²/3. For every m >= 0, integral of m (1 - r²/R²) = M (1 - 3/7), and it's at most the square root of (integral of m²)(integral over r < R of (1 - r²/R²)²) = that of (integral of m²)(32 pi R³/105). That gives integral of m² >= 15 M²/(14 pi R³), reached by 1 - r²/R². Averaging over arrangements keeps it, because x^(-3/2) is convex in x = s². ∎ This is the partner, for this noise, of bound B in [classical/heating](../classical/heating/REPORT.md).

**NUMERICAL.** a = 6 fm gives 0.049 W/kg. Copper's charge radius is 3.8823 fm (63) and 3.9022 fm (65), from the [IAEA table](https://www-nds.iaea.org/radii/charge_radii.csv). Fermi fits to its protons ([2505.04876](https://arxiv.org/abs/2505.04876)) put 2.3 to 4.1% outside 6 fm, so the first correction gives 0.045 to 0.047. The no-edge bound gives 0.071 at s = 3.9 fm and 0.049 at s = 4.42 fm. The full Fermi shapes give 0.075 to 0.079.

**Carbon-12. PROVED formula, given weak noise and Newton's pull; NUMERICAL value.** The rate up to the 4.44 MeV state is at least (G/hbar) times the self-energy of the transition's mass density. For a shape inside b that's (4 pi/5)(G/hbar)(2 m_u)² B(E2)/b⁵, which is 6.8 x 10^-16 per second at 4 fm.

**Linked noise.** If the kicks are linked to n, the product still holds for the *total* loss, but the sum doesn't. In 2611.17642 the noise on one object "is then unrestricted" in Regime II already. The published action has no such link: with the metric's history fixed, what's left is a phase and -(1/8) dT D0 dT.

## 2. Theorem 1: noise that is quiet in waves must excite matter

After a time t, a wave of wavenumber k has the energy t <N>_k, where <N>_k is the average of N over the line F_t(w - ck) = sin²(x t/2) x 2/(pi t x²), x = w - ck. (Exact for an undamped oscillator.) So

**q = (R_H³/6 pi²) (t/t_H) x integral of k² F_t N dw dk.** (2)

**Theorem 1. PROVED (from the setting above, without cosmic expansion).** Let W be any band of k in which the system is small (k times its size well below 1). Then

q x (Up + Down)/2 >= (R_H³/6 pi²)(K/10 pi²)(t/t_H) x [ integral over w, and over k in W, of k² u² sqrt(g F_t) ]².

If matter loses energy to gravity only at Einstein's rate A, the left side is q (Up + A/2).

*Proof.* Both (1) and (2) are sums of positive terms, so each still holds with k cut down to W. Multiply them and use Cauchy-Schwarz. N cancels. The kernel D is the average of the up and down rates, and Down - Up is what matter loses on balance. ∎

- **The first version let k run over everything. That's FALSE:** the bracket grows like k², so it's infinite, and matter isn't small there. The numbers always used k from u/2 to 3u/2.
- **"Up" on its own needs the last sentence.** See the friction remark below.
- N may have holes, spikes, memory or a preferred frame. It may depend on p² only.
- It uses the trade-off at the **same** w and k for the waves and for matter. No link to still fields is assumed.
- The bracket falls only like log(wt)/sqrt(t). So the bound on q hardly depends on how long the noise has run.
- If N may be anything except that it stays level within |k - u| < delta u, then the same steps give q (Up + A/2) >= (R_H³/6 pi²)(K delta c/5 pi²) [integral of u^4.5 sqrt(g) du]².
- For one sharp line sqrt(g) integrates to zero, so the bound for any noise needs a continuum, such as ionisation. A line needs level noise near it.
- It assumes that the summed energy of the waves gravitates. In the full equations, waves made from nothing need a matching term in the noise, which the published theory doesn't work out. Its authors do use the summed energy.
- Expansion isn't covered. We expect small factors.
- If N depends on direction, put the average over directions inside both integrals.

**Where the limits come from.** Xenon: we allow 10,000 events per tonne-year. XENONnT's whole 1 to 140 keV fit has about 3,700 in 1.16 tonne-years ([2207.11330](https://arxiv.org/abs/2207.11330), table I, read by the referee). Deuterium: every neutron SNO counted ([quant-ph/0411019](https://arxiv.org/abs/quant-ph/0411019)). Hydrogen: ionisation of thin clouds ([1111.6936](https://arxiv.org/abs/1111.6936)). The 28 micrometre line: a heating rate of 10^-27 erg per second per molecule ([1108.1345](https://arxiv.org/abs/1108.1345), eq (2)). For xenon and deuterium half of Einstein's emission rate is larger, so that is the ceiling used.

**Remark: friction (an escape). PROVED for an oscillator.** Let the record watch L = sqrt(kap/2)(x + i lam p). Its signal, sqrt(2 kap) <x>, and its noise don't depend on lam. The rates are Up = kap (1 - lam)²/4 and Down = kap (1 + lam)²/4, so (Up + Down)/2 = kap (1 + lam²)/4, never below the trade-off's kap/4. At lam = 1 it watches the lowering operator, and the ground state never moves. The price is Down - Up = kap lam, a drag on matter. To hide the kicks entirely one needs Down - Up >= 2X/q, where X is the right side of Theorem 1: for any noise about 100 per second in xenon and 10^17 in deuterium, and for level noise 10^37 and 10^54.

*Does the published theory allow it? No.* Its action (eq (5) of 2605.05375) has, at a fixed metric, matter's own phase and -(1/8) dT D0 dT. Drag needs a term that joins dT to the *sum* T+ + T-, and there's none beyond the pull of the field itself, which gives Einstein's A. Adding one means that matter answers to something besides the metric. Wider theories of a classical field and quantum matter do allow it (2504.10587, 2604.02484, 1408.6460).

*Copper is harder to hide.* A second referee finds that drag from a separate bath can't do it at any strength. Drag in the field's own response needs at least a few times 10^-4 per second, still growing past 10^20 hertz, from a cold bath ([REFEREE-6.md](../classical/REFEREE-6.md)). How cold is unsettled: that referee says below about 0.2 kelvin, and the paper's author says that formula fails at such short wavelengths. **FALSE, our earlier wording:** "Friction only takes heat out if it acts like a bath colder than the sample, here below a millikelvin." Vinante and Ulbricht say that with a bath near 1 kelvin the prediction is the same as with no friction.

**Remark: zero-point waves.** With n quanta per mode, the field's own noise and the least loss give Up >= Gamma [n + 1/(16n) - 1/2] = Gamma (4n - 1)²/(16n), where Gamma is Einstein's emission rate. It's zero at n = 1/4. So calm matter needs roughly the energy of zero-point waves.

## 3. Theorem 2: noise that depends only on p²

**Theorem 2. PROVED (undamped waves, response 1/p² near p² = 0, for N a positive measure).** Let N depend on p² alone. Then these can't both hold:

- (a) each wave's energy settles down instead of growing for ever
- (b) matter with any quadrupole transition at all has a finite excitation rate (strictly, a finite average of the up and down rates; the two go together when matter loses energy only at Einstein's rate).

*Proof.* At fixed k, near the light cone, dw is proportional to dp². The energy of a wave after time t is, up to constants, the integral of N(p²) sin²(p² tau)/(p²)² dp², with tau proportional to t. If it stays bounded for all t, then averaging over t shows that the integral of N/(p²)² near p² = 0 is finite. By (1), at fixed w, (b) needs the integral of 1/N near p² = 0 to be finite. Then Cauchy-Schwarz gives

(integral of dp²/|p²|)² <= (integral of N/(p²)²)(integral of 1/N) < infinity.

But the left side is infinite. ∎

**The growth may be only logarithmic, so this isn't a limit by itself.** For N = |x| ln^1.5(1/|x|) the energy rises from 18 to 11,000 as time runs from 10² to 10^34 (the referee's numbers). Theorem 1 does the work in practice. An N that goes negative isn't covered, and renormalised couplings may do that.

*The case N = 0 on the light cone* is covered. If N falls as fast as |p²| or faster, matter is excited infinitely fast. If it falls more slowly, the waves keep growing. The same step for a scalar is in T05-34, section 4, B3.

**Remark (KNOWN in substance: Pearle 1999).** With (b) true and N(p²) not zero, the wave energy is infinite at any time t > 0. The energy of a wave depends on k only through t/k, times a power of k. For large k it is at least a constant times (t/k)², so the sum over k, of k³ (t/k)² dk, has no upper end. Some of this is like ordinary vacuum energy, so the growth in Theorem 2 is the safer statement.

**Remark (running with p²).** A wave of wavenumber k that has travelled for time t only samples |p²| up to about k/(ct). For k = 10^10 per metre and the age of the universe, that is the noise at lengths of about 10^8 metres. So a strength that runs with p² can't tell a short wave from a very long one.

## 4. Theorem 3: strength that depends on wavelength only

**Theorem 3. PROVED (linear action, slow matter, any mass density >= 0).** Let waves and still fields share one N(k), and let each atom's mass lie within a of its centre. If solids gain P watts per kilogram or less, and no friction hides the heat, then

q >= (R_H³/6 pi²) (2/3) hbar² K/(2 pi²) x (3.33/a⁴)²/P.

*Proof.* Let s(k) be the rms size of an atom's form factor over directions, with s(0) = 1. Heat per kilogram is at least (2/3) hbar² K/(2 pi²) x integral of k⁴ s²/N dk, using alpha - beta >= (2/3) alpha. Cauchy-Schwarz against (R_H³/6 pi²) x integral of k² N dk gives J², where J is the integral of k³ s dk.

Bound J from below. Take f(r) = A (1 - r²/3b²) exp(-r²/2b²), with A chosen so that f(a) = 1. For b² > a²/3 it is at least 1 inside a. Its transform is A (2 pi)^1.5 b³ (kb)²/3 exp(-k²b²/2), at most C k with C = A (2 pi)^1.5 b⁴ e^(-1/2)/3. The atom's mass M is at most the integral of m f, which is at most C x integral of d³k/(2 pi)³ k |m(k)|, and so at most (C M/2 pi²) J. Hence J >= 2 pi²/C. The best b gives C = 5.93 a⁴ and J >= 3.33/a⁴. ∎

**Corollary. PROVED on the same terms, for atoms that are round on average and N of k alone.** Suppose only the wave part's N(k) is used, and matter moves at speed v through the frame in which N(k) is defined. Then the bound holds with 2/3 replaced by (4/15)(v/c)⁴. *Proof.* Moving matter has a stress rho v v. Its TT part, averaged over directions, is 4/15 of its square. ∎

If N also depends on frequency, a slow pattern (w = k v) and a wave (w = ck) are different points, and the corollary says nothing.

Linked noise doesn't affect Theorems 1 to 3, which use only Lemma 1.
