# Dead ends

- **One blur length for matter and noise.** It misses by at least 10^6 with sodium alone and 10^17 with Pathfinder, at the largest Gaussian blur the force tests allow.
- **Blurring matter and leaving the noise white.** The waves then have no shortest length, so their energy is infinite.
- **Cutting the noise off at a much longer length than the blur.** Impossible. Where gravity still pulls but has no noise, the loss of interference is infinite. For Gaussians the limit is 1.41 times the blur length.
- **Letting the noise strength run with wavelength, the same way for waves and still fields.** Covered by the same bound. FALSE as first written, which left out "the same way". If the wave part has its own noise, the bound says nothing.
- **Blurs with a slow tail, such as 1/(1 + k²l²).** Atomic nuclei still show through. With N = R, LIGO and Pathfinder clash by 10^17 before energy is even counted.
- **A blur that every observer agrees on.** It depends on p², which is zero for every wave, so it doesn't cut waves off.
- **"A blur of 1 to 39 micrometres survives."** FALSE as a general statement. The 39 is a limit on extra attraction as well as less of it. Blur gives less, and the limit there is 27 in the thesis behind the paper, or 28 to 31 in our refit. The lower end depends on the shape too.
- **Expecting sodium to set the least noise.** It never does. Heat in cold matter asks for more below about 0.3 micrometres and Pathfinder above that, by 5 x 10^10 at 37 micrometres.
- **Waves that count only as pressure.** Changes the answer by 2.8, against 10^16.
- **Using X-rays for the headline.** They need the noise to be white at 10^19 Hz. The result doesn't need them, so they're left out.
- **Our first check of the published Pathfinder limit** missed by 20%. The grid was coarser than the blur. With a finer one we get 2.98 x 10^-8 against the published 3 x 10^-8.
- **First two solvers for the any-shape floor.** Both gave far lower floors at 160 steps because they hadn't converged. An exact active-set solver closed the gap between the floor and the best shape to 0.1%.
- **Sharp cut-off in k.** Not a real blur, since it needs negative mass. Also excluded, at 21.5 micrometres and 10^17.7.
- **"Every positive blur is below 0.1 mm wide" (T05-22).** FALSE. A 0.3% tail that's 3 mm wide passes. A limit on spread needs a condition on the tail. A limit on R(k) at each wavenumber wouldn't.
