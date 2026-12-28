# D118. Check of the hemisphere and band limits

28 December 2026. AI proof check of [BAND](BAND.md) and the steps it uses
in [LIMIT](LIMIT.md). I found no gap for the stated matched cloud, both
polarisations, product band and fixed aperture in the pair frame.

**Failure test.** A ceiling of 68.63% at every finite a is FALSE. Comparing
with the incident hard amplitude and ignoring the radiation scores at least
2^(−a) since the binary entropy is at most ln 2. At a = 1/2 this exceeds
70%. The claimed **limit** with unlimited modes survives.

Could the receiver reconstruct the opposite hemisphere by reflecting the
observed field? In [D101](../d101/APERTURE.md) the TT projector at q is
identical to that at −q. After reflection the state at each axis n contains
two independent oscillator copies with identical coherent amplitudes.
The map from the even field to its restriction times √2 is an isometry
onto the hemisphere space. Consequently each copy carries half the
squared displacement and tracing out one still costs overlap exp(−a h/2).
The same map works on one of two opposite caps. The axis weight counts
the union of the two caps. The factor 1/2 acts on intensity alone.

Projecting any m selected functions into the eligible signal span gives
at most m modes. The discarded directions are vacuum, so a matrix element
in that vacuum simulates the original measurement. This also covers
complex mode choices. For a subband and vacuum loss, let λ include all
intensity factors. In the upper bound the integrated squared error from
the extra high modes on a fixed window is O(b s² m/L²) with b the effective
eligible parameter, at most the full-band error. With unrestricted modes
one can skip this truncation. The centred local squared slopes then add
to one, with observed part λ. In particular the unmeasured radial band
must be included in the residual. The positive-block window inequality
holds outcome by outcome, since the norms of B*B and BB* agree for
B = W_z D^(1/2). It costs no assumptions about decay across windows.

I checked [Gao and Adesso](https://arxiv.org/pdf/2611.33955), Theorem 1,
(10) and supplement §SV. At finite window width T the order-infinity
ensemble bound covers joint non-Gaussian measurements. For observed
squared slope t the inverse covariance update in LIMIT gives minimum
position variance V = (T⁻² + 4t)⁻¹. The real seed's one-coordinate reduced
covariance has determinant 1/4 + (1−t)V. Its thermal spectrum therefore
has top weight 2/(1 + √(1 + 4(1−t)V)), agreeing with the kernel calculation.
Squaring and taking T large at t = 1/2 gives 12 − 8√2 = 0.6862915…

For attainment, a fixed λ > 0 rescales all pilot separations by √λ.
This preserves the net tail estimate. Sending the pilot share to zero
after the local limit restores the full available slope. The nonnegative
homodyne integrand gives the required lower bound without revealing a
window label. The exterior compression in D101 only becomes cheaper
with loss. These checks leave the finite-a correction and finite-duration
collection unresolved.
