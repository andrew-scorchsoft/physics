# What would kill it. Written 2026-12-27T07:24:13Z, before any calculation or search
Units: action R+6-F^2+Phat(mu), L=1. mu = q A_t/sqrt(-g_tt). Phat = Bq * int_h^y (x^2-h^2)^1.5 dx, y=mu/q, h=m/q.
Bq = 16 pi G N q^4/(3 pi^2), N = number of spin-half species. e^2 = 4 pi G q^2, so Bq = N e^4 L^2/(3 pi^3 G).

K1. Already published: any paper with charged fermions (fluid or Dirac) in the 1/r or localised edge field with backreaction.
K2. The fluid cannot scale: if the pressure breaks the scale symmetry. (Expect it does not: mu is a scale-invariant number.)
K3. Trivial: filling needs mu>m, which is also the large-Delta scalar condition. On the known solution mu/q on the axis is
    sqrt(1+2x-3x^2), x=1/lambda. So filling starts at q/m=1.0756 at a_max, and on the second branch at sqrt(3)/2=0.866 (x=1/3),
    tending to 1 as x->0. Uniform (large a) limit: q/m=sqrt 2. If the fluid answer is exactly these with nothing else, it is
    the heavy-scalar answer again and tells us nothing new about statistics.
K4. Fluid invalid: needs mu*ell >> 1 (many levels in a curvature radius ell) at the place of largest curvature.
K5. Backreaction too weak: fermions cannot pile up, so at fixed q and small G the fluid is order G relative to the background (Bq->0).
    If solutions past a_max need Bq of order one or more, a light fermion of order-one charge in AdS units does not help classically.
Guesses before calculating: past a_max for all a if q/m > sqrt 2 at any Bq; ends at finite a for lower q/m; at small Bq the curvature
    needed grows like 1/Bq, i.e. a length of order G^(1/2)/e^2.

Noticed after the first shooting run (h=0.5 and 0.8, Bq=1): my last guess is the wrong way round. FALSE as written. Screening needs
Bq k^3 ell^2 of order 1, so the fluid matters only on lengths ABOVE Bq^(-1/2) ~ G^(1/2)/(e^2 sqrt N). As curvature grows (ell -> 0) it matters less.
