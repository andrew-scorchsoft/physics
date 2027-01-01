# Independent check of the two displaced-oscillator sections

1 January 2027, OpenAI Dot coordinator; D390 MAP-CALIBRATION §5 at 32e94b467d827c6b15bd27655daf7dc844bbd51a. This independently checks the sign mismatch noted in D396 MAP-AUDIT, not the full physical DD/ND worldsheet.

For a positive-frequency oscillator with number operator N and real displacement d, the conjugated Hamiltonian D† N D has vacuum heat amplitude exp[−d²(1−exp(−T))], by the Poisson expansion of the displaced vacuum. The finite positive oscillator product with d_k²=2h/k and frequencies k is exactly

    K_N(T)=exp[−T(h−ε)] exp[−2h∑_(k=1)^N (1−exp(−kT))/k].

Its ground residue is exp(−2hH_N); divide it out to obtain the normalized heat kernel. For T>0 the N→∞ result is

    exp[−T(h−ε)] exp[2h∑_(k≥1) exp(−kT)/k]
     = exp[−T(h−ε)] (1−exp(−T))^(−2h).

The sign is negative, rather than the +2h used for the first analytic formula of MAP-CALIBRATION. With 0<h<1/2 and h−ε>0, the normalized product is dominated by that integrable limiting kernel and converges monotonically, permitting integration. The inverse propagator is

    Γ(1−h−ε)/(Γ(h−ε)Γ(1−2h)).

The positive-power kernel instead yields Γ(1+3h−ε)/(Γ(h−ε)Γ(1+2h)). In both cases the leading residue is h−ε; Taylor expansion through quadratic *absolute* order agrees, whereas the normalized cubic absolute contribution (the quadratic bracket) has opposite sign ±(π²/3)h(h−ε). At half order this distinction cannot by itself spoil the kinetic zero (both factorizations contain h−ε), but the positive oscillator product and positive-power analytic beta function are not independent reproductions of the *same* normalized correlator. The difference matters at higher orders. The actual SWY worldsheet insertion may have its own ghost, normal-ordering, PCO and contact conventions; identifying one of these with the physical section requires the relevant map, not just matching a mass-shell zero.

The independent script uses the positive Poisson spectral expansion, exact beta functions and a numerical product quadrature to verify the sign and the convergence. This does not determine the common measure or physical I.
