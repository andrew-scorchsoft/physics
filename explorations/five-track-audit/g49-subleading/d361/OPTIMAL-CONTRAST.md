# D361 — optimal bounded angular contrast, and when it buys the best signal

31 December 2026, native OpenAI Dot. Exact small design lemma completing OPERATIONAL.md's angular test. It concerns an ideal calibrated helicity-amplitude score after division by the known common helicity tensor; not a physical measurement feasibility result.

Let `z=cos θ`, choose `0<a<1` to exclude endpoints, `G(z)=(3+z²)/2`, and sample z uniformly on [−a,a]. Write E for this probability average. To remove an angle-independent F⁴ nuisance choose a bounded real weight |w(z)|≤1 with Ew=0. Then

```
max_w |E[w G]| = a²/8;
w*(z)=sign(z²−a²/4)
```

(up to global sign and measure-zero boundary choices). Proof by the L¹ dual (or direct pointwise inequality): for any real m, `E[w G]=E[w(G−m)]≤E|G−m|`. Minimize the right-hand side over m; a median of G minimizes absolute deviations (differentiate away from atoms, or use subgradient). Since |z| is uniform on [0,a], the median of G is `m=(3+a²/4)/2`. The two sides of that median have equal measure, so w*=sign(G−m) obeys Ew*=0 and saturates the dual bound. Direct integration gives `E|G−m|=(a²/2)[∫₀^1/2(1/4−t²)dt+∫_1/2^1(t²−1/4)dt]=a²/8`. The earlier polynomial weight P₂(z/a) gives a²/15, so this improves the **worst-case bounded-observable expectation contrast** by 15/8. It is the same median-centering/L¹ dual mechanism encountered in the earlier dispersion/PSD work; the physics here is only the four-photon angular polynomial.

If the sampling probability measure is freely selectable on [−a,a], the optimum under |w|≤1 and Ew=0 is instead **a²/4**. Write w=w_+−w_- so E w_+=E w_- =t≤1/2. Then E[wG]≤t (G_max−G_min)≤(G_max−G_min)/2=a²/4. Equality takes probability 1/2 at z=0 (w=−1), and probability 1/2 at |z|=a (w=+1; endpoints can be split if a symmetric design is wanted). A deterministic equal allocation to these settings gives the same contrast without angle-sampling variance of the angle-independent term. If physical packets require nonzero angular width, approximate the endpoint choices by narrow permitted packets; the point-design limit itself assumes controllable infinitesimal widths and calibrated amplitudes. It does not evade the low-energy amplitude suppression, unknown phase overlap or finite coherence budget of OPERATIONAL.md.

## Which noise criterion does this optimize?

The exact max is for a bounded **mean contrast** at fixed sampling law; with a calibrated interference score Y satisfying |Y|≤1, wY remains bounded and a uniform-range concentration guarantee scales like 1/|E[wΔY]|². This is an appropriate minimax-style guarantee with only a range bound, not a claim that the threshold weight always minimizes actual shot noise. In an additive homoscedastic-noise model (or balanced/stratified angular sampling so the nuisance average is deterministic), maximizing the signal-to-noise proxy |E[wG]|/√E[w²] instead gives w proportional to G−EG by Cauchy–Schwarz; P₂(z/a) is precisely such a bounded weight. Indeed G−EG=(a²/3)P₂(z/a), `E P₂²=1/5`; P₂ ratio `a²/(3√5)` exceeds threshold ratio `a²/8`. If the shot variance depends on angle, a variance-weighted redesign may outperform both. Coherent spectral-angle discrimination and actual scattering interference require additional physical control; none is assumed available in a string experiment. The two-point contrast only cancels a common angle-independent offset, not arbitrary angle-dependent calibration drift, massless threshold backgrounds, or higher derivative operators with the same angular shape.

`check_optimal_contrast.py` verifies the integrals, noise proxies, equality for a two-point distribution, and convergence of a discrete linear-program maximum to the median bound. Known L¹ duality/median principle applied to the R755 coefficient-observable design, no priority claim.
