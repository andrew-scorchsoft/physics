# Dead ends
- **Universal law of slow scrambling:** FALSE. SYK chains, magnetic branes, momentum relaxation and a real CFT (at order 1/N) are counterexamples. See `agent-kill.md`.
- **Fisher information as a new constraint:** it restates stability and gives no extra bound.
- **Quoting mass formula (*) as new:** the neutral form is in Folkestad 2209.00013, after Hertog-Horowitz-Maeda. As written it diverges for mixed boundary conditions. Use the corrected form in `agent-proof.md`.
- **Reissner-Nordstrom speed as the minimum:** FALSE. There are explicit stable states below it.
- **v_B^2 >= (1+c_s^2)/2:** FALSE, by one reconstructed n=3 flow, though most flows obey it.
- **Feng-Lu exact v_B formula with scalar hair:** disagrees with our numerics on a published model. A paper must address it.
- **Numerical traps:** SLSQP from random starts stalls. The usual LDL pivot recursion gives false "stable" results on stiff throats. LSODA gave inconsistent repeat values in shooting. Evaluating d(C(1+u+w)) by differences near the boundary creates false negative modes; use the analytic derivative.
