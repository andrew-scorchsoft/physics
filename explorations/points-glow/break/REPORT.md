# Trying to break "empty space lights up"

27 December 2026. One agent, told the claim. Nobody else has checked this, including the short proofs. Lowest order in the coupling unless stated. Density is 1, and T is the height of the diamond-shaped region.

## Summary

**Verdict: DOWNGRADE.** The numbers are right, and I got them again by a different route. But the claim mixes two separate effects, and the growing part has nothing to do with interactions or with randomness.

| Chance per volume, φ³ and φ⁴ | Published link rule | Ordinary field with a cut-off |
| --- | --- | --- |
| **Points on a regular lattice** | Keeps rising, about T⁴ for φ⁴ | **Dark** |
| **Points at random** | Keeps rising | Constant: (density) × wⁿ |

Here w = W(x,x), the average field squared at a point.

- **The growth is already in the free field.** With the link rule, w rises with the size of the region. It does so on a sprinkling, and on a perfect cubic lattice that conserves momentum. No other choice of vacuum can cure it.
- **The cause is the number of links.** In four dimensions each point has more and more nearest neighbours as the region grows, all along its light cone.
- **The glow that's truly due to randomness is steady.** It's shot noise, and anyone would expect it.
- **It isn't harmless.** Low-energy modes get the full share that a volume rule predicts. The glow can't be written off as hidden Planck-scale junk.
- **The free vacuum is sick as well.** The link rule gives some modes negative energy, so a cold, smooth detector clicks with the coupling switched off.

**What the claim should become:** *"The published four-dimensional link rule doesn't settle to a field theory as the region grows. The average field squared rises without any sign of stopping, whatever vacuum you choose, on random points and on a lattice. The interacting glow is a symptom."*

**Who would use it:** people building fields on causal sets. [2611.38386](https://arxiv.org/abs/2611.38386) says in its introduction that the W(x,x) "are finite" and so "no renormalisation is needed". That's true for each finite set, which is its scope. But the values don't approach a limit as the set grows.

## The frozen tests

| Test, as written | Result |
| --- | --- |
| 3a. Do chances from two windows add? Volume or boundary? | **Survives.** They add, and follow the volume |
| 3b. A second field, coupled only to later points | **Survives**, but the signal is buried |
| 3c. Less than 1% as much reaches smooth modes as the volume rule predicts, and falling | **Survives.** About 140% to 230%, with no clear fall |
| 4. Does a lattice of the same density do the same? | **Fires.** It does the same, so drop the relativity claim |

### 3a. Two windows (NUMERICAL)

- Two smooth windows, one after the other or side by side. The cross term is 0.006% (φ³) and 0.0001% (φ⁴) of the total at 8,000 points, and it's shrinking.
- With sharp windows of four sizes, total over point term stays between 1.05 and 1.06 for φ³, and 1.01 to 1.02 for φ⁴. That's a volume rule.
- φ² is different. See below.

### 3b. A second field (NUMERICAL)

I used the exact order-g² formula for φ³, not just the noise term. The glow came from an early window, and the second field ψ, in its own vacuum, touched only later points.

- The extra clicks are real. They match simple noise from the early points to within 6% to 12% at 8,000 points for ψ on the points, and 7% to 22% for smooth detectors.
- **But ψ clicks anyway.** At 8,000 points, for gφψ, the baseline with no earlier glow is 0.17. The extra is 0.000006 g². The second field lights up through its own coupling, about 27,000 times more at g = 1.
- A smooth detector does the same with a free field. Its baseline rises from 0.34 to 0.97 as T doubles.

### 3c. Smooth or grainy? (NUMERICAL)

I projected the emitted quanta onto ordinary on-shell plane waves below a frequency Ω.

| φ⁴ | T = 9.4 | 11.1 | 13.2 | 15.7 |
| --- | ---: | ---: | ---: | ---: |
| Share of all quanta below Ω = 1 | 14% | 9.3% | 9.0% | 5.8% |
| Against the volume rule | 1.9 | 1.6 | 1.9 | 1.5 |
| Rate per volume below Ω = 1 | 0.00010 | 0.00016 | 0.00039 | 0.00059 |

**This test is badly posed.** "As much as the volume rule predicts" can be read two ways. Against the volume rule's prediction for those same modes, the ratio stays above 1. As a share of all quanta it falls, and for a low enough Ω it's bound to drop below 1%, because the grainy modes keep multiplying. That says nothing about harm. **The better test is the actual rate per volume below a fixed Ω, and that rises.** By that test it isn't hidden either.

*What it would mean (CONJECTURE, a long extrapolation).* Take Planck density and freeze w at 0.3, with no growth. The rate below 1 eV is then about λ² × 10⁸⁷ quanta per cubic metre per second. Low-energy matter would notice, unless λ were absurdly small.

### 4. The lattice

**With the same link rule, a lattice does the same.**

- **Which pairs are links on the cubic lattice?** Exactly the steps with t² − r² = 1, plus the shortest step along each light ray. PROVED for integer points: use the lattice's own Lorentz reflections to bring any step into the region t ≥ x + y + z, x ≥ y ≥ z ≥ 0. There it's a sum of (1,0,0,0) and light-like steps. A brute-force list agrees for t ≤ 5. There are infinitely many, and the count grows as T².
- **Infinite cubic lattice, momentum conserved exactly up to Umklapp** (NUMERICAL), with links kept up to length T:

| T | 4 | 8 | 16 | 32 | 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| w | 0.237 | 0.488 | 1.02 | 2.07 | 4.18 |
| φ⁴ rate / wⁿ | 1.05 | 1.05 | 0.87 | 1.09 | 1.00 |
| φ⁴ rate, × g²/4! | 0.0033 | 0.060 | 0.95 | 20 | 305 |

- So w rises in step with T and the φ⁴ rate about as T⁴. Conserving momentum saves nothing, because the link rule fills every momentum on the lattice and Umklapp does the rest. A soft cut-off on the links gives the same.
- **Finite diamonds, up to 8,000 points:** cubic, a random skewed lattice, and lattices jittered by 0.1 and 0.5 all rise. The skewed and jittered ones match the sprinkling to within 5% in w.
- **Boosting the lattice changes nothing.** The rule uses only the causal order, and a boost keeps that. PROVED. Only the region's shape changes.

**The better version of test 4 separates the field from the points.**

- *Lattice with an ordinary local wave equation*, same density, time step τ. Give the field a mass. If n × ω_max × τ < 2π, φⁿ is dark in the bulk: the energies can't add up to zero, even with Umklapp. PROVED. With a time step of 0.4 spacings, φ⁴ falls from 0.0005 of the point term to 3 × 10⁻¹⁰ as the duration rises from 6 to 97 (NUMERICAL). With 0.55 it glows steadily through Umklapp, at 2.5 times the point term.
- *The same kind of field at random points.* The average chance is a dark smooth part plus (density) × wⁿ × Σh². PROVED, a standard fact about Poisson points. Total over point term is 0.998 ± 0.006 for both φ³ and φ⁴ (NUMERICAL).

## Attacks on the foundations

### Is it the Sorkin–Johnston vacuum's fault? No

**PROVED. Of all possible vacua, the Sorkin–Johnston one has the smallest average w over the region.** Any state's real part R must satisfy R ± iΔ/2 ≥ 0. Trace this against the projectors onto positive and negative modes of iΔ and add. You get tr R ≥ ½ tr|Δ|, and the Sorkin–Johnston state reaches it. The same bound holds inside any part of a bigger region. So the trouble is in the retarded rule, not the state.

**PROVED ceiling.** w(x) ≤ ½ a √(number of links to x), with a = 1/(2π√6), by Cauchy–Schwarz. The average number of links to the middle point tends to about 0.96 T² (0.48 T² each way, a short integral), so the average w there can't outgrow T in the long run. The φ⁴ point term should then grow no faster than about T⁴. **So the T⁵ in the judge's table looks like a small-size effect.** I see the same: 5.0 at the last step, while the ceiling itself is still climbing as T^1.15.

**The floor isn't proved.** w sits at 0.64 to 0.71 of the ceiling on sprinklings, rising slowly, and at 0.72 to 0.78 on the infinite lattice. That w grows for ever is NUMERICAL. Counting four-step loops of links looks like a route to a proof.

### Does another retarded function help? None that I tried

All NUMERICAL, on sprinklings up to 4,000 points (one run at the top size), w in the middle:

| Rule | T = 7.9 | T = 13.2 | φ⁴ total / point term at the end |
| --- | ---: | ---: | ---: |
| Links | 0.116 | 0.244 | 1.02 |
| Exact average of the link rule, same points | 0.105 | 0.211 | 1.02 |
| The same, smeared to a tenth of the density | 0.036 | 0.073 | 1.06 |
| Links with mass 0.5 | 0.115 | 0.243 | 1.02 |
| Links with mass 1 | 0.114 | 0.245 | 1.01 |
| Inverse of the layered wave operator | 6.4 | 87 | 1.8 |
| Layered and smeared (0.2) | 0.64 | 1.7 | 1.02 |

- Smearing makes w smaller but doesn't stop the rise. Neither does mass: the links hug the light cone, where mass has no grip.
- The layered operators are worse. The sharp one runs away.
- In two dimensions w also creeps up, roughly as log T, even with a mass.

### The free field already has the problem

**Part of the link rule's vacuum has negative energy.** I took the average link rule into momentum space. Its weight at time-like momenta below a mass of about 3 has the opposite sign to the massless pole. The integral is exact and I checked it by brute force. So the Sorkin–Johnston rule files those modes with negative energy. For a detector at rest with gap 2, the average rule predicts a weight of 0.62. White noise at the level of w adds about 0.2. Sprinklings give 0.85 at 2,000 points, and 0.22 for the other sign.

[Belenchia, Benincasa and Liberati](https://arxiv.org/abs/1411.6513) already say, in their abstract, that the related averaged theory's "Hamiltonian is not positive definite" in four dimensions. So the general point is KNOWN. I didn't search for the link-rule version.

**This suggests averaging first won't give a dark vacuum either** (CONJECTURE). With negative-energy modes, the vacuum can decay with energy and momentum conserved. And a cut-off that respects relativity can't make that rate finite: [Cline, Jeon and Moore](https://arxiv.org/abs/hep-ph/0311312) say such ghost theories "are completely excluded" (abstract only read). That's worth testing under kill test 5.

**There's also white noise.** At wave number 2 with zero frequency, a smooth test function sees 0.300 per point at 8,000 points. The value of w is 0.302.

### The other questions

- **Normal ordering, mass or coupling counterterms.** They can't remove it. At first order the n-quantum part of a normal-ordered φⁿ is at right angles to anything with fewer quanta, so local terms with fewer fields only add to the chance. PROVED. The published rules don't normal order, which adds more. Shrinking g as the region grows would hold the rate down, but it would switch off the scattering too.
- **Does φ² vanish?** With the same strength at every point, yes, exactly. PROVED. With a smooth window, no: 0.64 of the point term at 8,000 points. The zero comes from cancellation across the whole region, right out to its edge. It isn't a local zero. In an ordinary cut-off field on a lattice, φ² does go dark with a smooth window.
- **When the lowest order exceeds 1.** It means what it should. φ² can be solved exactly (NUMERICAL evaluation): the chance of staying dark is close to exp(−lowest order) up to lowest-order values of about 8. For very strong coupling the exponent grows only as a logarithm. One point with φ⁴ shows the same. So growth without limit is a feature of weak coupling, and expansion in g fails once g·w^(n/2) is about 1.
- **Is it just the usual ultraviolet infinity, cut off at the spacing?** The non-zero steady rate is: λ² × density × wⁿ, as any sensible person would guess from shot noise. An ordinary cut-off field on a lattice with a short time step shows it isn't inevitable. The *growth* isn't given by dimensions alone. It comes from cutting off the field in a way that keeps relativity, which leaves infinitely many boosted links.
- **What about the claim that it's physical?** Energy pumped into smooth modes would be physical. But the free theory fails first, so the glow's size isn't a prediction about nature.

## What this leaves open

1. Can you prove that w grows without limit for the link rule on a sprinkling, or for *any* rule that depends only on the causal order and has the right average?
2. Is there a retarded rule on a sprinkling whose W(x,x) settles down without picking a frame?
3. For the averaged rule with its negative-energy modes, what is the vacuum decay rate, and is it infinite?

## How to repeat it

All in this folder. `lib.py` builds W from a real eigen-solve, not the judge's complex one. At 8,000 points it gives w = 0.304, against the judge's 0.294 at 7,000.

| Script | Output |
| --- | --- |
| `variants.py` | `out_link.txt`, `out_lattice.txt`, `out_rules.txt` |
| `slopes.py` | `out_slopes.txt` |
| `test3.py` | `out_test3.txt`, and side by side in `out_test3_table.txt` |
| `lattice_fourier.py` | `out_lattice_fourier.txt` |
| `proper_lattice.py` | `out_proper_lattice.txt` |
| `wrong_sign.py` | `out_wrong_sign.txt` |
| `expo.py` | `out_expo.txt` |
| `two_d.py` | `out_two_d.txt` (stopped early by a time limit) |

**Limits.** One run at 8,000 points for test 3, two for the main table, one for each lattice. Sprinklings only reach T = 16; the infinite lattice reaches 64. I opened [2402.08555](https://arxiv.org/abs/2402.08555) (sections 2, 3, 6 and 7), [2607.04980](https://arxiv.org/abs/2607.04980) (section 2) and the introduction of 2611.38386, and searched the text of six related papers. I found no one saying that w grows, but this isn't a full search. The full search should now look for that claim.
