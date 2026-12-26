# Log for T04-01

All entries 2026-12-26. Newest at the bottom.

## 1. Literature, opened and read (not from memory)

Search phrases used: "spectral dimension positivity Källén-Lehmann unitarity dimensional reduction lower bound theorem"; "spectral dimension reflection positivity no-go 1/p^4 ghost Bernstein concave"; "spectral dimension positive spectral function off-shell dark matter heat kernel greater than topological dimension"; "subordinated Brownian motion t^{d/2} p_t(0) monotone Bernstein spectral dimension Calcagni".

- **1006.0984** (Dvali, Folkerts, Germani 2010), section II, eqs 13-15. Positive densities give alpha/alpha_Einstein >= 1 **and never decreasing** in p^2. That is exactly our key lemma, d(p^2 G)/dp^2 >= 0. So the lemma is KNOWN. They say nothing about spectral dimension.
- **1605.08015** (Alkofer, D'Odorico, Saueressig, Versteegen), end of section 3.2: "Dimensional reduction in general seems to be at odd with unitarity", argued from the asymptotic power law only.
- **1810.03132** (a thesis, chapter 6): same argument, but says the reduction "is not necessarily in conflict with the unitarity of the underlying model", because the propagator is a dressed one.
- **1507.00330** (Belenchia, Benincasa, Marciano, Modesto), section IV: causal set d'Alembertians, regularised, reach dimension 2. They link this to a density that "evidence suggests" isn't positive for d > 2, and note that the positive version of Aslanbeigi and Saravani "starts off at 4, increases, and then asymptotes back to 4 from above". That is an example of our bound before it was stated.
- **1909.12207** (Kern, Huber, Alkofer): gluon propagators. Section I expects the opposite of our bound: "Local interactions which respect unitarity will always make the spectrum ... 'thinner', i.e., we expect ... a reduction of the spectral dimension".
- **hep-th/0508202** (Lauscher, Reuter), sections 2 and 3: two separate arguments for dimension 2. One is the graviton propagator 1/p^4. The other, the actual spectral dimension, comes from the running cosmological constant rescaling the Laplacian, not from a propagator.
- **2111.13232**, **2606.19321**, **2102.02217**: graviton spectral functions and their gauge dependence.

## 2. Exact hypotheses first (pen and paper)

Concavity is more than we need. The bound only uses "p^2 G(p^2) never decreases". That also covers a mass, a missing pole and a positive contact term, so the unit-weight massless pole in the registry claim isn't needed.

## 3. Kill test, written before running it

- **Test.** For random positive densities (poles, continua, power laws, any pole weight, with and without a massless pole) and d = 1 to 11, compute d_s(s) by quadrature over 12 decades of s.
- **It fails if** any converged value is below d by more than 1e-6.
- **Planted failures that must be caught first.** (a) A ghost, G = 1/x - 1/(x+M^2), must reach 2 in d = 4. (b) A *weak* ghost, one in which 2% of the weight is negative, must show d_s < d.
- **Published result to reproduce.** Causal set d'Alembertian of 1507.00330 in d = 2: value 2 at both ends with a peak near 2.2. In d = 4: value 2 at small s.
