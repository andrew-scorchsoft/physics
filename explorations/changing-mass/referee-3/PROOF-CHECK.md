# Check of Propositions A and B, written before opening the tester's report, tables or code

29 December 2026. Read so far: the folder README, Gravity 13's eq. (k4), `four-d/PROOF.md`, `four-d/KILL.md`.

| Step | Verdict |
| --- | --- |
| One insertion (1) | Correct, web by web. Needs the surface to be crossed once by every causal curve, and the *receiver's* label in the kernel. The mirror rule with the *sender's* label also has one insertion |
| Size of a kernel (2) | Correct. k² falls as n^-3/4, Jensen gives τ^-3/2 |
| Mecke and Cauchy–Schwarz (3) | Correct. The intervals (y,z) and (z,x) share no points. The second marked point adds at most 1 to a count |
| Volume element | Correct: the Jacobian of (s₁, s₂) is 4rτ, and r ≤ τ/2 |
| Proposition A | **Holds.** It never uses where the surface is, so it holds in every frame. It's for two single points |
| Proposition B | **Holds** for fixed switch time and fixed rapidity. The constant depends on the rapidity, so it isn't uniform in frame |
| "Noise over signal levels off" | Needs one missing line: the true wave's amplitude mustn't vanish. It doesn't. After the switch the two parts of each mode have sizes α, β with α² − β² = 1, so they can't cancel. And only an upper bound is proved: "stays bounded", not "levels off" |
| Blurred ends | Right idea, with a small gap. An inserted point can also *be* a source or receiver point of the other copy. Those extra terms are finite in number and are bounded in the same way, so the result stands |
| Density | C depends on ρ in the proof. In fact I₁ and I₂/ρ stay bounded as ρ → ∞, because the link's height squared (∝ ρ) is paid for by its width. But I₂/ρ does **not** go to zero |
