# Dead ends

- **Trusting scalar amplitudes alone.** With twelve supercharges, six-scalar amplitudes can look fine while amplitudes with spin have poles that no particle causes. Leaving this out gave the wrong answer that the idea fails (LOG entries 5, 7 and 8, all **FALSE**; `full.py` still prints that result and is kept only as a library). Cure: impose the residue wherever two like legs become collinear.
- **Trusting the published one-relation scheme for "what is free".** The six cyclic images of Z1 lose a rank when opposite legs are collinear ([14], [25], [36] = 0). Fine for finding relations, not for finding freedom. It gave "3 of 4 numbers free" at order Tr D^12 F^4 (**FALSE**). The right count is 1.
- **Copying the collinear proof of arXiv 2610.02124.** It needs Z1 and its conjugate in the same superamplitude. With twelve supercharges they aren't, and the allowed local terms don't cancel at its special point.
- **Explaining the relations at generic points where three spinors of each chirality are parallel.** They give no constraint where no pole vanishes too (LOG entries 22 and 24). The real mechanism is unexplained.
- **Small primes without a guard.** With a 22-bit prime, a denominator vanishes by accident in roughly one run in twenty, and one wrong equation is enough to remove a true solution. Reject those points.
- **Saving memory by cutting collinear points.** Gave a false "free" result twice. Check that the answer doesn't change when their number goes up.
