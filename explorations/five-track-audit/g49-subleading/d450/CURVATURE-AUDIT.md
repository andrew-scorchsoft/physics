# D431 MICRO-CURVATURE: scope of the separated-to-dissolved inference

**Verdict:** the radial reconstruction and static zero-flux normalization check survive. No derivation of the microscopic relative annulus or of the integrated hard source is supplied. We find no contradiction within the stated conditional hypotheses A1–A4; they are not consequences of radial algebra.

## Radial interpolation

From the actual SWY measure (2.26), odd saturation (3.3), transverse Gaussian (3.12) and Hopf measure (3.13), the scaled response has kernel \(r^2e^{-r^2}\sinh(2ur)/(2ur)\). For insertion \(r^j\) at Taylor order \((u^2)^n\), its ratio to the leading coefficient is \(\Gamma(n+(3+j)/2)/\Gamma(n+3/2)\). Divide by \(m_n=\Gamma(n+2)/\Gamma(n+3/2)\), then multiply by n+1. For j=−1,1,3 this gives \(1,n+1,(n+1)(n+2)\), a basis of all quadratics. The asymptotic coefficients follow by centering the shifted Gaussian at u. With \(P(n)=p_0+np_1+n^2p_2\), the result is
\[
 k_3=p_2,\quad k_1=p_1,\quad k_{-1}=p_0-p_1/2+p_2/4
\]
in D431's units. The separation functional is \(L=p_0-p_1+p_2\) in the previously established common polynomial reduction of D315/D367, and
\[
 \rho_0=L+k_1-k_3,\quad 2\rho_1=L+2k_1,\quad 3\rho_2=L+3k_1+3k_3.
\]
These are exact conditional interpolation formulas, not a proof that arbitrary string vertices fall into this response class. In particular equal integrated moments alone do not fix a separated-field density; the common local reduction/retained-mode transport is being assumed. D431's smooth nonpolynomial counterexample is not removed by the interpolation.

## Flux and what the annulus would have to do

The even static BPS energy follows from the usual D0/D4 central-charge projector for equal active flux on the relevant orientation, \(E/M_0=(1-f^2)/(1+f^2)\). [D448](https://github.com/andrew-scorchsoft/physics/blob/1c9576586a2a39761671257ff0053cfc17820264/explorations/five-track-audit/g49-subleading/d448/README.md) independently checks this projector, the leading translational norm and the fixed broken-charge Goldstino convention \((1+f^2)^4\). This is enough to exclude a |f|³ tree correction **if** the physical saddle is the BPS dissolved state in the indicated physical flux. It does not determine the hard source or relative annulus. D448 also explicitly finds different ordinary fluctuation corrections for two moving broken-charge measure choices despite identical static norm and relative photon rows. Do not infer the one-loop physical measure from the static norm.

DHK [hep-th/0011247v2](https://arxiv.org/abs/hep-th/0011247) §§1, 4 establish the FI-resolved Higgs description and distinguish boundary and Coulomb contributions in the dimensionally reduced theory. This supports the leading dissolved-model calibration, not a construction of the finite-string-scale supersymmetric dissolved BCFT or its relative determinant. The D431 zero-flux normalization using the four translational and eight odd zero modes yields \(16/(\pi^4 y^2)\) using SWY's conventions with \(\alpha'=1\); this agrees with the full leading Gaussian/Hopf integral. Removing the gauge-orbit factor is appropriate only for the Higgsed state and does not establish its physical relative annulus. A multiplicative factor \(1+b|f|+\cdots\) has the same zero-flux check and would change \(k_1\).

Integer-loop counting at fixed nonzero flux is compatible with regular perturbation theory around an isolated saddle. It is not a uniform estimate in the crossover \(|f|\sim\sqrt g\). The massive-state pairing argument in MICRO-CURVATURE and MICRO-HOLOMORPHY Test 2 needs relative continuum spectral control in the full string background; counting paired finite states is insufficient to establish a relative regulated determinant, its threshold behavior or a differentiable flux limit. The transverse tail in a noncommutative Yang–Mills approximation is not proof in the string-size small-flux regime. We have not computed that bound or annulus. The closed-leg derivative of the static action also needs the physical integrated marked soft-source identification, not only the classical BPS value.

Thus the three-number route is a useful reduction to explicit observables with nonzero controls, not a second unconditional proof. The next physical test remains the dissolved relative annulus's |f| term, including physical hard leg transport, or a construction of the common analytic source and no-boundary identity. No new classification or priority claim.
