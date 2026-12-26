# Log

- 26 December 2026. A constant trial function, the isothermal mode as a function of `v`, fails. See DEAD-ENDS.
- Softening any thin layer of the critical cloud lowers the largest compactness it can reach. Numerical.
- The variable Y = J/v from G08 has an equation without the softness in it. Comparing at equal v closes the argument, because Y² + 3Y + 4 is never zero. PROOF.md written. Not refereed yet.
- 26 December 2026. Literature search: Theorem 2 is known in substance (Cabrera Iglesias, October 2026). No earlier proof of Theorem 1 found. See LITERATURE.md.
- 26 December 2026. A hostile referee re-derived every step and found no fatal error. It found one wrong sign in a displayed equation, with nothing resting on it, and four small gaps: jumps, softness without limit at the centre, the conditions on P(rho), and missing definitions of stability. All repaired in PROOF.md. The repairs need a fresh referee.
- 26 December 2026. A second, fresh referee checked the repairs. It agrees that both theorems hold, and found one false sentence: "isothermal cloud with v(R) < v*" includes very concentrated, unstable clouds. Also three missing justifications. All fixed as it proposed. Nobody has read those last few sentences since.
- 26 December 2026. The blind solver, given only the question, found the same limit and its own proof. See reviews/blind-proof.md. It also searched clouds with slow phase changes and found nothing above the same limit. That part is numerical.
- 26 December 2026. No counterexample in 15.9 million clouds, including slow phase changes and stiffer perturbations.
- 26 December 2026. That suggested a stronger theorem. With B = uX the softness cancels even when perturbations are stiffer than the static cloud. A barrier with one free function works, and the check reduces to two inequalities in one variable, certified with interval arithmetic. STRONGER.md written, not refereed.
- 26 December 2026. Correction: the version of certify.py pushed in bf43bca failed its lower fence. Three settings had been run at once with mixed-up output, and the wrong one was saved. The right one (degree 24) passes, and its coefficients are now frozen in the script.
- 26 December 2026. A third referee checked Theorem 3 and rebuilt its computer step independently. No fatal error. Three small gaps filled. It also caught wording that claimed too much: gas that can't shed heat has a faster sound speed, so its limit is higher when stated in terms of temperature.
- 26 December 2026. A fifth referee read only the repairs. Two small gaps closed. It found a counterexample to our remark that the limit in terms of temperature simply rises by gamma: a stable polytrope with GM/(R c_T²) = 4.50 on average, above 4.06. The remark now covers only gas at one temperature.
