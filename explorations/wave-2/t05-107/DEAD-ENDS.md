# Dead ends for T05-107

- **"The fixed-momentum result settles it."** FALSE. For Gaussian noise, different momenta are uncorrelated, so one momentum at a time is enough. With infinite variance they needn't be, and the field has no value at a single momentum.
- **"Rare enough jumps survive."** Not if they're sprinkled. A heavier tail changes how fast the decoherence total diverges, never whether it does.
- **Kicks along light rays, tuned with extra derivatives.** At first sight, a kick like k k times the third derivative of delta(k.x - s) gets weaker as it is boosted, and gives a finite total. It isn't an escape. To define it you need the field away from the wavefront, and that secretly picks a second direction. Averaging over that direction brings the infinity back.
- **Powers of p.k.** A jump k k |p.k|^{-r} is fully invariant and looks weaker for large k. At fixed momentum it still runs along an endless orbit, so the total is infinite.
- **Extending Lemma 2 to sums with infinite averages.** Counting suggests that power laws down to index 2/3 could be excluded, but the slab sums no longer converge as integrals. Not proved, and it can't reach index 0 in any case.
- **Lemma 2 for electric currents.** FALSE. The largest line integral along a light ray is invariant, finite and non-zero.
- **A maximum principle over the whole group.** "Go to where the noise is largest, and show it must be larger still nearby" is right for any single field. It gives no contradiction, because most of a big ball of boosts lies near its edge.
- **"No random field at all" by analogy with bounded functions.** The analogy points the other way. See the Weiss example in PROOF.md, section 6.
- **A timelike control with a narrow envelope.** It leaks a little spacelike momentum, and the total grows again beyond rapidity 3.
- **"With no fixed vector, the only invariant probability law is the one stuck at zero", for the whole of SO(2,1).** FALSE. In the one-dimensional representation where the time-reversing part flips the sign, a fair coin on +1 and -1 is invariant. True for the part connected to the identity, which is all the proof uses. Spin-2 isn't affected.
- **"Kicks that feel spin destroy the ring's superposition infinitely fast", as a theorem.** Not proved. Theorem 3 says only that decoherence can't be finite and continuous for every source. For the ring it's a numerical result, for point-like jumps.
- **"Noise with no memory fails, whatever its statistics."** Too wide. It must also be local, and its decoherence must depend only on the difference. Tumulka's relativistic jumping model has finite rates because its jumps depend on the state.
