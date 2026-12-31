# Lead agent's note, written before any subagent had reported

31 December 2026. Kept as written, so that the independence of the later calculations can be judged.

**Why k = 1 hides something.** A disk with w, w̄, w, w̄ has two D(-1) boundary segments and two D3 segments. With one D3-brane the instanton colours contract along the D(-1) segments only. So one disk gives

    P = (w̄ⁱ·w_i)(w̄ʲ·w_j)   and   Q = (w̄ʲ·w_i)(w̄ⁱ·w_j)

at the same order in g_s. By Fierz, Tr WᶜWᶜ = 2P − Q and (Tr Wᶜ)² = 2Q − P. So "a single disk has a single trace, hence no double trace" is a wrong argument when N = 1. |Tr W|² is allowed at the same order. Only its coefficient can rule it out.

**SWY Appendix B.** Their contact integrand is the exact derivative d/dx (π/2K(x))². Its integral over 0 < x < 1 is −1, not zero, in each cyclic order. They discard it because the two orders cancel. That is right for k = 1. For k > 1 the two orders carry different colour, so each stays.

**What it is worth.** With the printed magnitudes the ξ¹ exchange gives 1 × Q and the contact piece gives ± 2(P − Q).

- Sign +: total 2P − Q = Tr WᶜWᶜ, and the coefficient of |Tr W|² is exactly zero.
- Sign −: total 3Q − 2P = −(1/3) Tr WᶜWᶜ + (4/3)|Tr W|², which is not bounded below.

Following SWY's printed index conventions literally I get the minus sign. I don't trust that: the sign can't be seen at k = 1. The subagents have not been told any of this. They have been told that a sign error there would be invisible.

**Expected on a torus.** If the D3 directions have finite volume V, the twist correlator tends to a constant v ∝ α′²/V as x → 1. The total becomes Tr WᶜWᶜ + v|Tr W|². It would agree with Maccaferri and Merlano ([1801.07607](https://arxiv.org/abs/1801.07607)), whose zero-momentum action has both squares, and remove the second one for an infinite brane.

**A second route, also written before the agents reported.** Write the quartic as (1/16C)[α₁ Tr WᶜWᶜ + α₂ |Tr W|²]. At k = 1 both terms are the same number, so SWY's one-instanton disk measures α₁ + α₂. They find α₁ + α₂ = 1. If supersymmetry with the IKKT coefficient fixes α₁ = 1, then α₂ = 0 with no new disk at all. This uses supersymmetry for α₁. The colour-ordered disk would not.

**What α₂ would do.** Shifting the total FI triplet leaves Z_k unchanged (the Ward identity in #151 and Theorem B). So the generating function of T = Tr W is that of a Gaussian with variance 8Ck in each of three components. A term (α₂/16C)|T|² then multiplies Z_k by (1 + kα₂)^(−3/2), and the amplitude, which has four more powers of T, by (1 + kα₂)^(−7/2).
