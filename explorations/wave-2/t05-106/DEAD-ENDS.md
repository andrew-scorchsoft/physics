# Dead ends for T05-106

- **"Horizons decohere static masses, so the claim must fail."** FALSE, though it is what the scorer and I both expected. Invariant positive kernels do see static masses, and lose coherence at a rate like H^5. But decoherence is only the price of a response. No *causal* response can be bought with it.
- **"A response that breaks the symmetry escapes easily."** FALSE. Counting suggests it: on the closed three-sphere, the harmonic with label n has only n - 1 blind sources, so a response has lots of freedom left. But the past of a small device never covers the whole sphere. On that region the blind sources, taken together, can approximate anything.
- **Classifying every invariant kernel first.** Not needed. The proof only needs sources on which *all* of them vanish. A full classification would still help the expanding-half question.
- **Using scalar tachyons as blind sources.** They aren't blind. At the special masses, scalars are unitary in de Sitter space. The clash of signs needs at least two helicities.
- **Dividing by k^2 to get a potential.** Too large near the infinite past, so the bound fails. Integrate up from the past instead (PROOF.md, section 3, step 2).
- **Running the theorem on the expanding half alone.** The proof fails there, because each blind source has an antipodal copy in the other half. Cut in two, neither piece is blind (checked in `verify.py`).
- **Settling the expanding half numerically at one wavenumber.** Inconclusive. See LOG.md, section 9.
- **Selling the sign clash as new.** It isn't. Bonifacio and others (1812.08167) and Sun (2111.04591) have it.
- **"Any response to fine detail on the expanding half is suppressed by exp(-k/2H), so the gap is tiny."** FALSE. It holds for one family of long-lasting packets. The exponent measures how slowly the packet changes, not the horizon. Shorter packets of the same wavenumber aren't suppressed.
- **"So it couldn't give a force that depends on where things are within a laboratory."** FALSE as an inference, for the same reason.
- **"The gap closes as the horizon goes to infinity."** FALSE as an inference. Our bound goes to zero only because our packet then lasts for ever.
- **Hoping that the expanding half can be closed like the whole space.** The referee's example (PROOF.md, section 5) says that it can't, unless the response must share the symmetry too. No fresh referee has checked the example.
- **Corollary 1 without a response that shares the symmetry.** FALSE. A response to the trace alone can pick out a family of cosmic observers, and has non-zero Weyl curvature.
