# Log

## 2026-12-26

- Read both ideas (T15-25, T15-48), the project rules and the data split. Working only from published numbers.
- Downloaded and opened 40-odd arXiv sources. Early finding: a lot of this is already published.
  - 2112.05054 already says the LIGO inspiral limits on the quartic operator could have been ruled out by causality alone.
  - 2410.10973 already asks which detectors could see scalar Gauss-Bonnet gravity inside its infrared-causality bound.
  - 2607.19293 (GWTC-5.0 tests of GR) already maps ringdown to a Gauss-Bonnet length and reports a small-coupling check.
  - 2612.13577 already runs a weak-coupling check on 49 inspiral limits and on GW250114.

## 2026-12-26, second reading pass

- 2411.17893 (Maenaut et al.), read from source: cubic 34.3 km, quartic-1 35.0 km, quartic-2 38.7 km from combined ringdowns. They say causality arguments "rather illustrate the difficulty to construct EFT models".
- 2610.28721 (October 2026): argues a similar ringdown-stability bound is only reached where the expansion fails. Close to our worry about the scalar Gauss-Bonnet infrared-causality bound, but for a different bound (decay time, not time delay). Must be credited.
- 2401.05524 (Melville): carries a cut-off factor (epsilon) through the pure-gravity bounds. Checking whether it already contains the sensitivity we were going to point out.
- No direct published scalar Gauss-Bonnet ringdown limit from GW250114 found so far. 2512.03713 says its coupling posterior "remains only weakly informative".
- scripts/sgb_delay.py: rebuilt the Nie et al. time-delay integrals. Reproduces their alpha <= 1.1e-5 (l about 1600) if one printed denominator reads 2(J-2)x+3, a typo in print, not in their number.
- Found at that crossing: alpha*J is about 30. The second-order eigenvalue expansion needs alpha*J well below 1, because the scalar and even gravitational potentials differ only by 4A0/x^3. Suspect the quoted bound is outside its own expansion. Testing by direct integration next.
- Dead end recorded: our earlier idea that the bound falls as the sixth power of the cut-off factor follows from the same expansion, so it is probably wrong too.
- scripts/coupled.py: integrated the coupled equations directly. With alpha*J = 0.1 to 30 the time advance grows as alpha, not alpha^2. At l=100, alpha*J=30: direct -2.10, published expansion -16.2, first-order mixing -2.12. Using the paper's own mixing potentials instead of our eikonal one changes this by under 0.1% (l=30). **Correction after refereeing:** at small alpha*J this is the advance of a fixed mixed packet, not the eigenchannel delay the paper describes. For that delay the published formula is accurate up to alpha*J of about 1.
- So the scalar Gauss-Bonnet infrared-causality bound of 2410.10973 looks about 60 times too tight in alpha at its own settings (gamma 0.9, omega=Lambda): 6.6e-4, not 1.1e-5. Needs an outside check.
- 2205.08551 (Serra et al.), eq. for delta_pm and timedel: scalar-graviton mixing already gives a delay linear in the coupling. KNOWN. Their printed matrix elements agree with our weak-field coefficient; their final eigenvalue looks a factor 4 smaller than their own matrix entries (b_pm carries a 1/2). To check in verify.py.
- 2608.10871 opened: photon and graviton scattering only, no scalar mixing, does not discuss 2410.10973's bound.
- T15-48 kill test fired: at 18.3 km a 60-sun, spin 0.7 remnant shifts by 0.013 to 0.028 per cent in frequency, up to 0.10 per cent in damping.
- Direct run at the corrected crossing (l=212, alpha 6.64e-4): omega times delay = -0.9995.
- verify.py: all checks pass, about 40 s.
- Searches on 26 December 2026 found no comment or erratum on 2410.10973 about this.
- Not done: independent referee, spin, second-order terms in alpha, direct dCS run.

## Hidden events (SPLIT.csv) named here

We used published limits only. No strain, posterior samples or population statistics were opened.
GW190814, GW230529_181500, GW230627_015337, GW230927_153832, GW241127_061008, GW250114_082203.
Seen in papers but not used in a number: GW151226, GW241011_233834.

## 26 December 2026, after the referee report

- All six required fixes applied to README.md. No fix disputed. Old headline marked FALSE and kept.
- Threshold wording: every calculation already used 1/omega. Only the name "one cycle" was wrong. Column names changed in results/ and scripts/verify.py.
- scripts/gamma_scan.py: closed two-channel formula for both kinds of delay. Against the referee's full solution at l=100 it agrees to 1 per cent, and it reproduces 7.5e-4 (eigenchannel, gamma 0.9) and 4.9e-6 (gamma 0.99).
- At equal gamma from 0.5 to 0.99 the solved bound is 33 to 76 times looser than the published formula. alpha*J at the crossing is 27/gamma, so the expansion fails there at every gamma.
- scripts/event_scan.py: no event verdict survives gamma 0.5 to 0.99 and both tests. All now "undecided".
- Theses downloaded from INSPIRE and searched in full text. Alviani (2026) chapter 4.3 has the flat-space scalar-graviton phase matrix with entries linear in the coupling, but no black hole scattering and no comment on the bound. Marinellis (2025) cites the paper twice and calculates no delays for it.
- 2611.39472 read from source: calls for a coupled-channel delay analysis, does not do one.
- COMMENT-DRAFT.md written. Not sent to anyone.
